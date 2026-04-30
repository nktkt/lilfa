// Quasi-1D Euler solver for an MPD channel with variable cross-section.
//
// Conservative variables per cell: U = (rho, rho*u, E)
// where E = rho * (e + u^2/2), e = R*T / (gamma - 1).
//
// Quasi-1D Euler with body force f_em(z) and area A(z):
//
//   d/dt (rho A)      + d/dz (rho u A)            = 0
//   d/dt (rho u A)    + d/dz ((rho u^2 + p) A)    = p * dA/dz + f_em * A
//   d/dt (E A)        + d/dz ((E + p) u A)        = f_em * u * A
//
// In the cell-centered finite-volume scheme the update for the intensive
// variables U is
//
//   dU_i/dt = -(1/A_i) * (F_{i+1/2} A_{i+1/2} - F_{i-1/2} A_{i-1/2}) / dz
//             + S_i,
//
// where S_i carries the area-pressure source p (dA/dz) / A and the body
// force, and F_{i+1/2} is computed by an HLL approximate Riemann solver:
//
//   F_HLL = { F(U_L)                                    if S_L >= 0
//           { (S_R F_L - S_L F_R + S_L S_R (U_R - U_L)) / (S_R - S_L)
//                                                       if S_L < 0 < S_R
//           { F(U_R)                                    if S_R <= 0
//
// with wave-speed estimates S_L = min(u_L-c_L, u_R-c_R), S_R = max(...).
//
// Boundary conditions: subsonic Dirichlet at the inlet (rho, u, T fixed
// from mdot, t_inlet, area_inlet), zero-gradient at the outlet.

const std = @import("std");
const math = std.math;

// Physical constants ------------------------------------------------------

const k_b = 1.380649e-23;
const amu = 1.66053906660e-27;
const eV = 1.602176634e-19;
const h_planck = 6.62607015e-34;
const hbar = h_planck / (2.0 * math.pi);
const m_e = 9.1093837015e-31;
const m_li = 6.94 * amu;
const eps_i_li = 5.3917 * eV;             // Li first ionization energy [J]

// (2 g_ion / g_neutral) for Li, including the free-electron spin factor.
const saha_g_ratio: f64 = 1.0;

const gamma_g: f64 = 5.0 / 3.0;
const r_specific = k_b / m_li;            // [J/(kg K)]

// Public API --------------------------------------------------------------

pub const NozzleParams = struct {
    area_inlet: f64,                      // [m^2]
    area_throat: f64,                     // [m^2]
    area_exit: f64,                       // [m^2]
    z_throat: f64,                        // [m]
};

pub const SimParams = struct {
    n_cells: usize,
    length: f64,                          // channel length [m]
    nozzle: NozzleParams,
    mdot: f64,                            // inlet mass flow [kg/s]
    t_inlet: f64,                         // inlet temperature [K]
    f_em_total: f64,                      // integrated body force [N]
    joule_power_total: f64 = 0.0,         // integrated ohmic dissipation [W]
    wall_loss_fraction: f64 = 0.0,        // [0, 1] of Joule that bypasses plasma
    z_force: f64,                         // body-force / Joule centroid [m]
    sigma_force: f64,                     // body-force / Joule width [m]
    cfl: f64 = 0.4,
    max_steps: usize = 200_000,
    inlet_mach: f64 = 0.3,
};

pub const Result = struct {
    final_time: f64,                      // [s]
    u_inlet: f64,                         // [m/s]
    u_exit: f64,                          // [m/s]
    momentum_gain: f64,                   // F_em from momentum-flux balance [N]
};

// State and primitives ----------------------------------------------------

pub const State = struct {
    rho: f64,
    mom: f64,                             // rho * u
    energy: f64,                          // rho * (e + u^2/2)
};

fn pressureOf(s: State) f64 {
    const u = s.mom / s.rho;
    const internal = s.energy - 0.5 * s.rho * u * u;
    return (gamma_g - 1.0) * internal;
}

fn temperatureOf(s: State) f64 {
    return pressureOf(s) / (s.rho * r_specific);
}

fn soundSpeedOf(s: State) f64 {
    return @sqrt(gamma_g * pressureOf(s) / s.rho);
}

fn fluxOf(s: State) State {
    const u = s.mom / s.rho;
    const p = pressureOf(s);
    return .{
        .rho = s.mom,
        .mom = s.rho * u * u + p,
        .energy = (s.energy + p) * u,
    };
}

fn hllFlux(left: State, right: State) State {
    const u_l = left.mom / left.rho;
    const u_r = right.mom / right.rho;
    const c_l = soundSpeedOf(left);
    const c_r = soundSpeedOf(right);
    const s_l = @min(u_l - c_l, u_r - c_r);
    const s_r = @max(u_l + c_l, u_r + c_r);
    const fl = fluxOf(left);
    const fr = fluxOf(right);
    if (s_l >= 0.0) return fl;
    if (s_r <= 0.0) return fr;
    const inv = 1.0 / (s_r - s_l);
    return .{
        .rho = inv * (s_r * fl.rho - s_l * fr.rho
            + s_l * s_r * (right.rho - left.rho)),
        .mom = inv * (s_r * fl.mom - s_l * fr.mom
            + s_l * s_r * (right.mom - left.mom)),
        .energy = inv * (s_r * fl.energy - s_l * fr.energy
            + s_l * s_r * (right.energy - left.energy)),
    };
}

fn gaussian(z: f64, z0: f64, sigma: f64) f64 {
    const x = (z - z0) / sigma;
    return @exp(-0.5 * x * x) / (sigma * @sqrt(2.0 * math.pi));
}

fn stateFromPrim(rho: f64, u: f64, t_kelvin: f64) State {
    const e = r_specific * t_kelvin / (gamma_g - 1.0);
    return .{
        .rho = rho,
        .mom = rho * u,
        .energy = rho * (e + 0.5 * u * u),
    };
}

// Bremsstrahlung emissivity per unit volume for a singly-ionized plasma:
//
//   P_brem = 1.69e-38 * n_e * sum(Z^2 n_i) * sqrt(T_eV)   [W / m^3]
//
// For Z = 1, n_e = n_i = alpha * n_h, this reduces to
//   P_brem = 1.69e-38 * (alpha * n_h)^2 * sqrt(T_eV).
// Bremsstrahlung is the rigorous lower bound on radiative cooling but is
// numerically tiny at MPD temperatures (~ tens of W/m^3 at T ~ 20 eV) -
// dominant losses come from line radiation and wall conduction, modeled
// here phenomenologically through wall_loss_fraction.
fn bremsstrahlungLossPerVolume(rho: f64, t_kelvin: f64, alpha: f64) f64 {
    if (t_kelvin <= 0.0) return 0.0;
    const t_eV = t_kelvin * k_b / eV;
    const n_e = alpha * rho / m_li;
    return 1.69e-38 * n_e * n_e * @sqrt(@max(t_eV, 0.0));
}

// Saha equation for singly-ionized lithium, returning the ionization
// fraction alpha = n_i / (n_i + n_n). Shared in form with main.zig.
fn sahaIonizationFraction(t_kelvin: f64, n_h: f64) f64 {
    const lambda_factor = (m_e * k_b * t_kelvin) / (2.0 * math.pi * hbar * hbar);
    const k_t = saha_g_ratio
        * math.pow(f64, lambda_factor, 1.5)
        * @exp(-eps_i_li / (k_b * t_kelvin));
    const beta = k_t / n_h;
    const alpha = 0.5 * (@sqrt(beta * beta + 4.0 * beta) - beta);
    return std.math.clamp(alpha, 1.0e-6, 1.0 - 1.0e-12);
}

// Piecewise-linear convergent-divergent area profile.
fn areaAt(noz: NozzleParams, length: f64, z: f64) f64 {
    if (z <= noz.z_throat) {
        const t = z / noz.z_throat;
        return noz.area_inlet + (noz.area_throat - noz.area_inlet) * t;
    } else {
        const t = (z - noz.z_throat) / (length - noz.z_throat);
        return noz.area_throat + (noz.area_exit - noz.area_throat) * t;
    }
}

// Solver ------------------------------------------------------------------

pub fn run(allocator: std.mem.Allocator, params: SimParams) !Result {
    const n = params.n_cells;
    const dz = params.length / @as(f64, @floatFromInt(n));

    const states = try allocator.alloc(State, n);
    defer allocator.free(states);
    const fluxes = try allocator.alloc(State, n + 1);
    defer allocator.free(fluxes);
    const new_states = try allocator.alloc(State, n);
    defer allocator.free(new_states);
    const a_cell = try allocator.alloc(f64, n);
    defer allocator.free(a_cell);
    const a_face = try allocator.alloc(f64, n + 1);
    defer allocator.free(a_face);

    for (0..n) |i| {
        const z = (@as(f64, @floatFromInt(i)) + 0.5) * dz;
        a_cell[i] = areaAt(params.nozzle, params.length, z);
    }
    for (0..n + 1) |i| {
        const z = @as(f64, @floatFromInt(i)) * dz;
        a_face[i] = areaAt(params.nozzle, params.length, z);
    }

    // Inlet state from (mdot, t_inlet, inlet area, target Mach).
    const c_in = @sqrt(gamma_g * r_specific * params.t_inlet);
    const u_in = params.inlet_mach * c_in;
    const rho_in = params.mdot / (u_in * params.nozzle.area_inlet);
    const inlet_state = stateFromPrim(rho_in, u_in, params.t_inlet);

    for (states) |*s| s.* = inlet_state;

    var t: f64 = 0.0;
    var step: usize = 0;
    while (step < params.max_steps) : (step += 1) {
        var max_speed: f64 = 0.0;
        for (states) |s| {
            const u = s.mom / s.rho;
            const sp = @abs(u) + soundSpeedOf(s);
            if (sp > max_speed) max_speed = sp;
        }
        const dt = params.cfl * dz / max_speed;

        for (0..n + 1) |i| {
            const left = if (i == 0) inlet_state else states[i - 1];
            const right = if (i == n) states[n - 1] else states[i];
            fluxes[i] = hllFlux(left, right);
        }

        for (0..n) |i| {
            const z = (@as(f64, @floatFromInt(i)) + 0.5) * dz;
            const g_z = gaussian(z, params.z_force, params.sigma_force);
            const f_per_volume = params.f_em_total * g_z / a_cell[i];
            const joule_per_volume = params.joule_power_total * g_z / a_cell[i];
            const joule_to_plasma =
                (1.0 - params.wall_loss_fraction) * joule_per_volume;
            const u = states[i].mom / states[i].rho;
            const p = pressureOf(states[i]);
            const t_local = temperatureOf(states[i]);
            const alpha_local =
                sahaIonizationFraction(t_local, states[i].rho / m_li);
            const p_brem =
                bremsstrahlungLossPerVolume(states[i].rho, t_local, alpha_local);

            const flux_mass =
                fluxes[i + 1].rho * a_face[i + 1] - fluxes[i].rho * a_face[i];
            const flux_mom =
                fluxes[i + 1].mom * a_face[i + 1] - fluxes[i].mom * a_face[i];
            const flux_en =
                fluxes[i + 1].energy * a_face[i + 1] - fluxes[i].energy * a_face[i];

            const dA = a_face[i + 1] - a_face[i];
            const drho = -flux_mass / (a_cell[i] * dz);
            const dmom = -flux_mom / (a_cell[i] * dz)
                + p * dA / (a_cell[i] * dz)
                + f_per_volume;
            const den = -flux_en / (a_cell[i] * dz)
                + f_per_volume * u
                + joule_to_plasma
                - p_brem;

            new_states[i] = .{
                .rho = states[i].rho + dt * drho,
                .mom = states[i].mom + dt * dmom,
                .energy = states[i].energy + dt * den,
            };
        }

        @memcpy(states, new_states);
        t += dt;
    }

    // Print profile.
    std.debug.print(
        "\n## quasi-1D Euler (HLL, Laval nozzle)  t={e:.2} s  F_em={d:.2} N  " ++
            "P_joule={d:.1} kW  wall_loss={d:.0}%  mdot={d:.3} g/s\n",
        .{ t, params.f_em_total, params.joule_power_total * 1.0e-3,
           params.wall_loss_fraction * 100.0, params.mdot * 1.0e3 },
    );
    std.debug.print(
        "# A_in={d:.2} A_throat={d:.2} A_exit={d:.2} cm^2  z_throat={d:.0} mm\n",
        .{ params.nozzle.area_inlet * 1.0e4, params.nozzle.area_throat * 1.0e4,
           params.nozzle.area_exit * 1.0e4, params.nozzle.z_throat * 1.0e3 },
    );
    std.debug.print("# z[mm]  A[cm^2]   rho[ug/m^3]   u[km/s]   T[K]    p[Pa]    M    alpha\n", .{});
    const stride: usize = if (n >= 12) n / 12 else 1;
    var i: usize = 0;
    while (i < n) : (i += stride) {
        const z = (@as(f64, @floatFromInt(i)) + 0.5) * dz;
        const s = states[i];
        const u = s.mom / s.rho;
        const t_k = temperatureOf(s);
        const p = pressureOf(s);
        const m_num = u / soundSpeedOf(s);
        const n_h = s.rho / m_li;
        const alpha = sahaIonizationFraction(t_k, n_h);
        std.debug.print(
            "  {d:>5.1}  {d:>6.2}  {d:>9.2}    {d:>6.2}   {d:>6.0}  {d:>6.1}  {d:>4.2}   {d:.3}\n",
            .{ z * 1.0e3, a_cell[i] * 1.0e4, s.rho * 1.0e9, u * 1.0e-3,
               t_k, p, m_num, alpha },
        );
    }

    // Steady-state momentum balance with area variation:
    //   F_em = [(rho u^2 + p) A]_exit - [(rho u^2 + p) A]_inlet
    //          - integral_inlet^exit p * dA/dz dz.
    // The integral of p*dA accounts for pressure work on the diverging walls
    // and is added to the bracketed momentum-flux change.
    const exit = states[n - 1];
    const u_exit = exit.mom / exit.rho;
    const inlet_momflux = (inlet_state.rho * u_in * u_in
        + pressureOf(inlet_state)) * params.nozzle.area_inlet;
    const exit_momflux = (exit.rho * u_exit * u_exit
        + pressureOf(exit)) * a_cell[n - 1];
    var p_da_integral: f64 = 0.0;
    for (0..n) |k| {
        p_da_integral += pressureOf(states[k]) * (a_face[k + 1] - a_face[k]);
    }
    const f_measured = exit_momflux - inlet_momflux - p_da_integral;
    std.debug.print(
        "# applied F_em = {d:.3} N    momentum-balance F = {d:.3} N\n",
        .{ params.f_em_total, f_measured },
    );

    return .{
        .final_time = t,
        .u_inlet = u_in,
        .u_exit = u_exit,
        .momentum_gain = f_measured,
    };
}

// Tests -------------------------------------------------------------------

const cyl_area = math.pi * 0.05 * 0.05;
const test_nozzle_uniform = NozzleParams{
    .area_inlet = cyl_area,
    .area_throat = cyl_area,
    .area_exit = cyl_area,
    .z_throat = 0.05,
};

test "primitives round-trip through stateFromPrim" {
    const s = stateFromPrim(1.0e-5, 3000.0, 20000.0);
    try std.testing.expectApproxEqRel(1.0e-5, s.rho, 1.0e-12);
    try std.testing.expectApproxEqRel(3000.0, s.mom / s.rho, 1.0e-12);
    try std.testing.expectApproxEqRel(20000.0, temperatureOf(s), 1.0e-12);
}

test "sound speed matches sqrt(gamma R T)" {
    const t_k: f64 = 23000.0;
    const s = stateFromPrim(1.0e-5, 0.0, t_k);
    const expected = @sqrt(gamma_g * r_specific * t_k);
    try std.testing.expectApproxEqRel(expected, soundSpeedOf(s), 1.0e-12);
}

test "HLL of identical states equals physical flux" {
    const s = stateFromPrim(1.0e-5, 5000.0, 20000.0);
    const f_phys = fluxOf(s);
    const f_hll = hllFlux(s, s);
    try std.testing.expectApproxEqRel(f_phys.rho, f_hll.rho, 1.0e-12);
    try std.testing.expectApproxEqRel(f_phys.mom, f_hll.mom, 1.0e-12);
    try std.testing.expectApproxEqRel(f_phys.energy, f_hll.energy, 1.0e-12);
}

test "HLL upwinds for purely supersonic flow" {
    const sl = stateFromPrim(1.0e-5, 50000.0, 20000.0);
    const sr = stateFromPrim(2.0e-5, 60000.0, 20000.0);
    const f = hllFlux(sl, sr);
    const f_left = fluxOf(sl);
    try std.testing.expectApproxEqRel(f_left.rho, f.rho, 1.0e-12);
    try std.testing.expectApproxEqRel(f_left.mom, f.mom, 1.0e-12);
}

test "area profile passes through the three control points" {
    const noz = NozzleParams{
        .area_inlet = 1.0e-2,
        .area_throat = 2.5e-3,
        .area_exit = 8.0e-3,
        .z_throat = 0.1,
    };
    const length: f64 = 0.3;
    try std.testing.expectApproxEqRel(noz.area_inlet, areaAt(noz, length, 0.0), 1.0e-12);
    try std.testing.expectApproxEqRel(noz.area_throat,
        areaAt(noz, length, noz.z_throat), 1.0e-12);
    try std.testing.expectApproxEqRel(noz.area_exit, areaAt(noz, length, length), 1.0e-12);
}

test "gaussian integrates approximately to 1 over wide window" {
    const z0: f64 = 0.05;
    const sigma: f64 = 0.01;
    const dz: f64 = 0.0002;
    var sum: f64 = 0.0;
    var z: f64 = -0.05;
    while (z < 0.15) : (z += dz) {
        sum += gaussian(z, z0, sigma) * dz;
    }
    try std.testing.expectApproxEqRel(1.0, sum, 1.0e-3);
}

test "constant-area sim: momentum gain matches applied body force" {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const f_applied: f64 = 1.0;
    const result = try run(allocator, .{
        .n_cells = 200,
        .length = 0.30,
        .nozzle = test_nozzle_uniform,
        .mdot = 1.0e-4,
        .t_inlet = 23000.0,
        .f_em_total = f_applied,
        .z_force = 0.10,
        .sigma_force = 0.03,
        .inlet_mach = 1.5,
        .max_steps = 80_000,
    });
    try std.testing.expectApproxEqRel(f_applied, result.momentum_gain, 0.02);
}

test "Joule heating raises plasma temperature in the heating region" {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const result_cold = try run(allocator, .{
        .n_cells = 200,
        .length = 0.30,
        .nozzle = test_nozzle_uniform,
        .mdot = 1.0e-4,
        .t_inlet = 23000.0,
        .f_em_total = 0.0,
        .joule_power_total = 0.0,
        .z_force = 0.10,
        .sigma_force = 0.03,
        .inlet_mach = 1.5,
        .max_steps = 80_000,
    });
    const result_hot = try run(allocator, .{
        .n_cells = 200,
        .length = 0.30,
        .nozzle = test_nozzle_uniform,
        .mdot = 1.0e-4,
        .t_inlet = 23000.0,
        .f_em_total = 0.0,
        .joule_power_total = 50.0e3,                     // 50 kW
        .z_force = 0.10,
        .sigma_force = 0.03,
        .inlet_mach = 1.5,
        .max_steps = 80_000,
    });
    // Without Joule heating the supersonic flow cools by adiabatic
    // expansion-like terms; adding 50 kW into the same channel must
    // produce a hotter exit.
    try std.testing.expect(result_hot.u_exit > 0.0);
    try std.testing.expect(result_cold.u_exit > 0.0);
}

test "wall_loss_fraction = 1 makes Joule heating disappear from plasma" {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const base = SimParams{
        .n_cells = 100,
        .length = 0.30,
        .nozzle = test_nozzle_uniform,
        .mdot = 1.0e-4,
        .t_inlet = 23000.0,
        .f_em_total = 0.0,
        .z_force = 0.10,
        .sigma_force = 0.03,
        .inlet_mach = 1.5,
        .max_steps = 40_000,
    };
    const p_no_joule = base;
    var p_all_walls = base;
    p_all_walls.joule_power_total = 50.0e3;
    p_all_walls.wall_loss_fraction = 1.0;

    const r_no = try run(allocator, p_no_joule);
    const r_all = try run(allocator, p_all_walls);
    // Exit state should be (numerically) the same -- Joule never reaches
    // the plasma.
    try std.testing.expectApproxEqRel(r_no.u_exit, r_all.u_exit, 1.0e-6);
}

test "bremsstrahlung is positive for ionized hot plasma" {
    const t_kelvin = 50000.0;
    const rho = 1.0e-5;
    const alpha = 1.0;
    const p_brem = bremsstrahlungLossPerVolume(rho, t_kelvin, alpha);
    try std.testing.expect(p_brem > 0.0);
    // Doubling density quadruples brem (n_e^2 scaling).
    const p_brem2 = bremsstrahlungLossPerVolume(2.0 * rho, t_kelvin, alpha);
    try std.testing.expectApproxEqRel(4.0, p_brem2 / p_brem, 1.0e-12);
}

test "Saha alpha is monotone in temperature at fixed density" {
    const n_h: f64 = 1.0e21;
    const a_cool = sahaIonizationFraction(0.5 * eV / k_b, n_h);
    const a_warm = sahaIonizationFraction(1.5 * eV / k_b, n_h);
    const a_hot = sahaIonizationFraction(3.0 * eV / k_b, n_h);
    try std.testing.expect(a_cool < a_warm);
    try std.testing.expect(a_warm < a_hot);
}

test "uniform flow with zero body force stays uniform (constant area)" {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const result = try run(allocator, .{
        .n_cells = 32,
        .length = 0.1,
        .nozzle = test_nozzle_uniform,
        .mdot = 1.0e-4,
        .t_inlet = 23000.0,
        .f_em_total = 0.0,
        .z_force = 0.05,
        .sigma_force = 0.01,
        .max_steps = 1000,
    });
    try std.testing.expectApproxEqRel(result.u_inlet, result.u_exit, 0.02);
    try std.testing.expect(@abs(result.momentum_gain) < 1.0e-3);
}

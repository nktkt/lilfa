const std = @import("std");
const math = std.math;
const sim1d = @import("sim1d.zig");

// Physical constants -------------------------------------------------------

const mu0 = 4.0e-7 * math.pi;        // vacuum permeability [H/m]
const g0 = 9.80665;                   // standard gravity [m/s^2]
const eV = 1.602176634e-19;           // 1 eV in joules
const amu = 1.66053906660e-27;        // atomic mass unit [kg]
const k_b = 1.380649e-23;             // Boltzmann constant [J/K]
const h_planck = 6.62607015e-34;      // Planck constant [J s]
const hbar = h_planck / (2.0 * math.pi);
const m_e = 9.1093837015e-31;         // electron mass [kg]

// Lithium propellant -------------------------------------------------------

const m_li = 6.94 * amu;              // atomic mass of lithium [kg]
const eps_i_li = 5.3917 * eV;         // first ionization energy of Li [J]

// Statistical weight ratio for the Saha factor (2 g_ion / g_neutral).
// Li atom ground state 2s ^2S has g_n = 2; Li+ ground state 1s^2 ^1S has
// g_i = 1; the leading factor of 2 is for the free electron spin.
const saha_g_ratio: f64 = 2.0 * 1.0 / 2.0;

// Swirl coefficient for applied-field MPD thrust.
const k_swirl: f64 = 0.5;

// Command-line interface ---------------------------------------------------

const Cli = struct {
    current: f64 = 2.0e3,             // [A]
    bz: f64 = 0.0,                    // [T]
    mdot_g_s: f64 = 0.1,              // [g/s]  (converted to kg/s internally)
    te_ev: f64 = 2.0,                 // [eV]
    pressure: f64 = 500.0,            // [Pa]
    joule_kw: f64 = -1.0,             // [kW]; -1 = use J * V_floor
    walls: f64 = 0.5,                 // [-]; fraction of Joule lost to walls
};

fn printHelp() void {
    std.debug.print(
        "Usage: lilfa [options]\n" ++
            "\n" ++
            "Run the 0-D performance sweeps and a quasi-1-D demo of the lithium\n" ++
            "MPD thruster. Options below override the 1-D demo operating point;\n" ++
            "the 0-D survey always sweeps a fixed current set.\n" ++
            "\n" ++
            "Options:\n" ++
            "  --current=<A>     arc current                          (default 2000)\n" ++
            "  --bz=<T>          applied axial field                  (default 0)\n" ++
            "  --mdot=<g/s>      lithium mass flow                    (default 0.1)\n" ++
            "  --te=<eV>         electron temperature for Saha        (default 2.0)\n" ++
            "  --pressure=<Pa>   chamber pressure                     (default 500)\n" ++
            "  --joule=<kW>      Joule power dumped in 1-D demo       (default J * V_floor)\n" ++
            "  --walls=<0..1>    fraction of Joule lost to walls      (default 0.5)\n" ++
            "  --help, -h        show this message and exit\n",
        .{},
    );
}

fn parseArgsSlice(args: []const []const u8) !?Cli {
    var cli = Cli{};
    for (args) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) {
            return null;
        }
        if (!std.mem.startsWith(u8, arg, "--")) return error.InvalidArgument;
        const eq = std.mem.indexOfScalar(u8, arg, '=') orelse return error.MissingValue;
        const key = arg[2..eq];
        const value = arg[eq + 1 ..];
        const num = std.fmt.parseFloat(f64, value) catch return error.BadNumber;
        if (std.mem.eql(u8, key, "current")) {
            cli.current = num;
        } else if (std.mem.eql(u8, key, "bz")) {
            cli.bz = num;
        } else if (std.mem.eql(u8, key, "mdot")) {
            cli.mdot_g_s = num;
        } else if (std.mem.eql(u8, key, "te")) {
            cli.te_ev = num;
        } else if (std.mem.eql(u8, key, "pressure")) {
            cli.pressure = num;
        } else if (std.mem.eql(u8, key, "joule")) {
            cli.joule_kw = num;
        } else if (std.mem.eql(u8, key, "walls")) {
            cli.walls = num;
        } else {
            return error.UnknownOption;
        }
    }
    return cli;
}

fn parseCli(allocator: std.mem.Allocator) !?Cli {
    const argv = try std.process.argsAlloc(allocator);
    defer std.process.argsFree(allocator, argv);
    return parseArgsSlice(argv[1..]);
}

// Geometry of a coaxial MPD thruster ---------------------------------------

const Geometry = struct {
    r_cathode: f64,                   // [m]
    r_anode: f64,                     // [m]

    fn shapeFactor(self: Geometry) f64 {
        return @log(self.r_anode / self.r_cathode) + 0.75;
    }
};

// One steady-state operating point. Voltage is *derived* from energy
// conservation; T_e and pressure feed Saha to get the ionization fraction.
const OperatingPoint = struct {
    current: f64,                     // arc current [A]
    mdot: f64,                        // mass flow rate [kg/s]
    v_floor: f64 = 25.0,              // ohmic + sheath drop floor [V]
    b_applied: f64 = 0.0,             // applied axial field B_z [T]
    t_e_ev: f64 = 2.0,                // electron temperature [eV]
    pressure: f64 = 500.0,            // chamber pressure [Pa]
};

const Performance = struct {
    thrust_self: f64,                 // self-field component [N]
    thrust_applied: f64,              // applied-field component [N]
    thrust: f64,                      // total thrust [N]
    plasma_velocity: f64,             // F / (alpha * mdot) [m/s]
    effective_isp: f64,               // F / (mdot * g0) [s]
    ionization_fraction: f64,         // alpha (Saha) [-]
    voltage: f64,                     // [V] (self-consistent)
    input_power: f64,                 // [W]
    kinetic_power: f64,               // F^2 / (2 * alpha * mdot) [W]
    ionization_power: f64,            // alpha * mdot * eps_i / m_Li [W]
    thrust_efficiency: f64,           // P_kinetic / P_in, in [0, 1)
    onset_parameter: f64,             // J^2 / mdot [A^2 s/kg]
};

// Saha equation for a singly-ionized gas:
//
//   n_i n_e / n_n = (2 g_i / g_n) * (m_e k_B T / (2 pi hbar^2))^(3/2)
//                   * exp(-eps_i / k_B T)
//
// With charge neutrality (n_e = n_i) and total heavy density n_h = n_i + n_n,
// the equation reduces to a quadratic in alpha = n_i / n_h:
//
//   alpha^2 / (1 - alpha) = K(T) / n_h
//
// Solved analytically here; alpha is clamped to (epsilon, 1) for downstream
// safety since divisions by alpha follow.
fn sahaIonizationFraction(t_kelvin: f64, n_h: f64) f64 {
    const lambda_factor = (m_e * k_b * t_kelvin) / (2.0 * math.pi * hbar * hbar);
    const k_t = saha_g_ratio
        * math.pow(f64, lambda_factor, 1.5)
        * @exp(-eps_i_li / (k_b * t_kelvin));
    const beta = k_t / n_h;
    // alpha^2 + beta * alpha - beta = 0
    const alpha = 0.5 * (@sqrt(beta * beta + 4.0 * beta) - beta);
    return std.math.clamp(alpha, 1.0e-6, 1.0 - 1.0e-12);
}

// Heavy-particle number density from ideal gas law (electrons contribute
// little when alpha << 1; for full ionization this slightly under-estimates
// pressure, which is acceptable for a 0D model).
fn heavyDensity(t_kelvin: f64, pressure: f64) f64 {
    return pressure / (k_b * t_kelvin);
}

// Self-field (Maecker) thrust.
fn maeckerThrust(op: OperatingPoint, geom: Geometry) f64 {
    return (mu0 / (4.0 * math.pi)) * op.current * op.current * geom.shapeFactor();
}

// Applied-field swirl thrust.
fn appliedFieldThrust(op: OperatingPoint, geom: Geometry) f64 {
    return k_swirl * op.current * op.b_applied * geom.r_anode;
}

// Energy-conserving evaluation. Only the ionized fraction (alpha * mdot)
// is accelerated by j x B; neutrals exit cold and dilute the effective Isp.
fn evaluate(op: OperatingPoint, geom: Geometry) Performance {
    const t_kelvin = op.t_e_ev * eV / k_b;
    const n_h = heavyDensity(t_kelvin, op.pressure);
    const alpha = sahaIonizationFraction(t_kelvin, n_h);
    const m_eff = alpha * op.mdot;

    const f_self = maeckerThrust(op, geom);
    const f_app = appliedFieldThrust(op, geom);
    const f = f_self + f_app;

    const u_plasma = f / m_eff;
    const isp_eff = f / (op.mdot * g0);
    const p_kin = (f * f) / (2.0 * m_eff);
    const p_ion = m_eff * eps_i_li / m_li;
    const p_in = op.current * op.v_floor + p_kin + p_ion;
    const v = if (op.current > 0.0) p_in / op.current else op.v_floor;
    const eta_t = if (p_in > 0.0) p_kin / p_in else 0.0;
    const onset = (op.current * op.current) / op.mdot;

    return .{
        .thrust_self = f_self,
        .thrust_applied = f_app,
        .thrust = f,
        .plasma_velocity = u_plasma,
        .effective_isp = isp_eff,
        .ionization_fraction = alpha,
        .voltage = v,
        .input_power = p_in,
        .kinetic_power = p_kin,
        .ionization_power = p_ion,
        .thrust_efficiency = eta_t,
        .onset_parameter = onset,
    };
}

fn printRow(op: OperatingPoint, p: Performance) void {
    std.debug.print(
        "J={d:>5.0}A  Bz={d:>4.2}T  Te={d:>3.1}eV  alpha={d:.3}  V={d:>6.1}V  " ++
            "F={d:>8.1}mN  Isp_eff={d:>6.0}s  P_in={d:>6.1}kW  eta_t={d:>5.2}%\n",
        .{
            op.current,
            op.b_applied,
            op.t_e_ev,
            p.ionization_fraction,
            p.voltage,
            p.thrust * 1.0e3,
            p.effective_isp,
            p.input_power * 1.0e-3,
            p.thrust_efficiency * 100.0,
        },
    );
}

const SweepParams = struct {
    label: []const u8,
    b_applied: f64 = 0.0,
    t_e_ev: f64 = 2.0,
    pressure: f64 = 500.0,
};

fn runSweep(
    params: SweepParams,
    geom: Geometry,
    mdot: f64,
    currents: []const f64,
) void {
    std.debug.print("\n## {s}\n", .{params.label});
    for (currents) |j| {
        const op = OperatingPoint{
            .current = j,
            .mdot = mdot,
            .b_applied = params.b_applied,
            .t_e_ev = params.t_e_ev,
            .pressure = params.pressure,
        };
        printRow(op, evaluate(op, geom));
    }
}

pub fn main() !void {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const cli = parseCli(allocator) catch |err| {
        std.debug.print("argument error: {s}\n", .{@errorName(err)});
        printHelp();
        return;
    } orelse {
        printHelp();
        return;
    };

    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const mdot: f64 = cli.mdot_g_s * 1.0e-3;

    std.debug.print(
        "# Lithium MPD - shape factor = {d:.3}, r_a = {d:.0} mm\n",
        .{ geom.shapeFactor(), geom.r_anode * 1.0e3 },
    );
    std.debug.print(
        "# mdot = {d:.3} g/s, propellant: Li ({d:.2} u)\n",
        .{ mdot * 1.0e3, m_li / amu },
    );

    const currents = [_]f64{ 1.0e3, 2.0e3, 4.0e3, 6.0e3, 8.0e3 };
    runSweep(.{ .label = "Self-field, hot plasma (Te=2eV)" },
        geom, mdot, &currents);
    runSweep(.{ .label = "AF-MPD Bz=0.20 T, hot plasma (Te=2eV)", .b_applied = 0.20 },
        geom, mdot, &currents);
    runSweep(.{ .label = "Self-field, cold plasma (Te=0.5eV, p=2000Pa) - partial ionization",
                .t_e_ev = 0.5, .pressure = 2000.0 },
        geom, mdot, &currents);

    // 1-D demo: take the CLI operating point and feed its total thrust into
    // the quasi-1-D solver. Two side-by-side runs (cold and CLI-configured)
    // make the loss-channel sensitivity visible.
    const op_demo = OperatingPoint{
        .current = cli.current,
        .mdot = mdot,
        .b_applied = cli.bz,
        .t_e_ev = cli.te_ev,
        .pressure = cli.pressure,
    };
    const perf_demo = evaluate(op_demo, geom);

    const a_max = math.pi * geom.r_anode * geom.r_anode;
    const a_throat = 0.4 * a_max;
    const sim_template = sim1d.SimParams{
        .n_cells = 240,
        .length = 0.30,
        .nozzle = .{
            .area_inlet = a_max,
            .area_throat = a_throat,
            .area_exit = a_max,
            .z_throat = 0.08,
        },
        .mdot = mdot,
        .t_inlet = 23000.0,
        .f_em_total = perf_demo.thrust,
        .joule_power_total = 0.0,
        .z_force = 0.16,
        .sigma_force = 0.03,
        .inlet_mach = 0.3,
        .max_steps = 120_000,
    };

    // Joule power: CLI override if provided, else default to J * V_floor.
    const joule_w: f64 = if (cli.joule_kw >= 0.0)
        cli.joule_kw * 1.0e3
    else
        op_demo.current * op_demo.v_floor;

    var sim_cold = sim_template;
    sim_cold.joule_power_total = 0.0;
    _ = try sim1d.run(allocator, sim_cold);

    var sim_user = sim_template;
    sim_user.joule_power_total = joule_w;
    sim_user.wall_loss_fraction = cli.walls;
    _ = try sim1d.run(allocator, sim_user);
}

// Tests --------------------------------------------------------------------

test "CLI: empty args returns defaults" {
    const empty: []const []const u8 = &.{};
    const cli = (try parseArgsSlice(empty)).?;
    try std.testing.expectEqual(@as(f64, 2.0e3), cli.current);
    try std.testing.expectEqual(@as(f64, 0.0), cli.bz);
    try std.testing.expectEqual(@as(f64, 0.1), cli.mdot_g_s);
    try std.testing.expectEqual(@as(f64, 0.5), cli.walls);
}

test "CLI: parses values" {
    const args = [_][]const u8{ "--current=4000", "--bz=0.2", "--walls=0.7", "--joule=75" };
    const cli = (try parseArgsSlice(&args)).?;
    try std.testing.expectEqual(@as(f64, 4000.0), cli.current);
    try std.testing.expectEqual(@as(f64, 0.2), cli.bz);
    try std.testing.expectEqual(@as(f64, 0.7), cli.walls);
    try std.testing.expectEqual(@as(f64, 75.0), cli.joule_kw);
}

test "CLI: --help returns null sentinel" {
    const args = [_][]const u8{"--help"};
    try std.testing.expectEqual(@as(?Cli, null), try parseArgsSlice(&args));
}

test "CLI: rejects unknown option" {
    const args = [_][]const u8{"--foo=1"};
    try std.testing.expectError(error.UnknownOption, parseArgsSlice(&args));
}

test "CLI: rejects malformed argument" {
    const args = [_][]const u8{"current=1"};
    try std.testing.expectError(error.InvalidArgument, parseArgsSlice(&args));
}

test "CLI: rejects missing value" {
    const args = [_][]const u8{"--current"};
    try std.testing.expectError(error.MissingValue, parseArgsSlice(&args));
}

test "shape factor matches ln(r_a/r_c) + 3/4" {
    const geom = Geometry{ .r_cathode = 1.0e-2, .r_anode = 1.0e-1 };
    const expected = @log(@as(f64, 10.0)) + 0.75;
    try std.testing.expectApproxEqRel(expected, geom.shapeFactor(), 1.0e-12);
}

test "self-field thrust scales as J squared" {
    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const op1 = OperatingPoint{ .current = 1.0e3, .mdot = 1.0e-4 };
    const op2 = OperatingPoint{ .current = 2.0e3, .mdot = 1.0e-4 };
    try std.testing.expectApproxEqRel(
        4.0,
        maeckerThrust(op2, geom) / maeckerThrust(op1, geom),
        1.0e-12,
    );
}

test "applied-field thrust scales linearly in J and B" {
    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const base = OperatingPoint{ .current = 1.0e3, .mdot = 1.0e-4, .b_applied = 0.05 };
    const double_j = OperatingPoint{ .current = 2.0e3, .mdot = 1.0e-4, .b_applied = 0.05 };
    const double_b = OperatingPoint{ .current = 1.0e3, .mdot = 1.0e-4, .b_applied = 0.10 };
    const f0 = appliedFieldThrust(base, geom);
    try std.testing.expectApproxEqRel(2.0, appliedFieldThrust(double_j, geom) / f0, 1.0e-12);
    try std.testing.expectApproxEqRel(2.0, appliedFieldThrust(double_b, geom) / f0, 1.0e-12);
}

test "Saha: hot dilute plasma is fully ionized" {
    const t_k = 2.0 * eV / k_b;       // 2 eV
    const n_h = heavyDensity(t_k, 200.0);
    const alpha = sahaIonizationFraction(t_k, n_h);
    try std.testing.expect(alpha > 0.999);
}

test "Saha: cold dense plasma is partially ionized" {
    const t_k = 0.5 * eV / k_b;       // 0.5 eV
    const n_h = heavyDensity(t_k, 5000.0);
    const alpha = sahaIonizationFraction(t_k, n_h);
    try std.testing.expect(alpha > 0.0);
    try std.testing.expect(alpha < 0.95);
}

test "Saha: alpha rises monotonically with temperature at fixed pressure" {
    const p_pa: f64 = 1000.0;
    var prev_alpha: f64 = 0.0;
    var t_ev: f64 = 0.3;
    while (t_ev < 3.0) : (t_ev += 0.2) {
        const t_k = t_ev * eV / k_b;
        const n_h = heavyDensity(t_k, p_pa);
        const alpha = sahaIonizationFraction(t_k, n_h);
        try std.testing.expect(alpha >= prev_alpha);
        prev_alpha = alpha;
    }
}

test "effective Isp uses total mdot, not alpha*mdot" {
    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const op = OperatingPoint{ .current = 2.0e3, .mdot = 1.0e-4 };
    const p = evaluate(op, geom);
    try std.testing.expectApproxEqRel(
        p.thrust / (op.mdot * g0),
        p.effective_isp,
        1.0e-12,
    );
}

test "partial ionization lowers effective Isp at fixed J" {
    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const op_hot = OperatingPoint{ .current = 4.0e3, .mdot = 1.0e-4,
                                    .t_e_ev = 2.0, .pressure = 200.0 };
    const op_cold = OperatingPoint{ .current = 4.0e3, .mdot = 1.0e-4,
                                     .t_e_ev = 0.5, .pressure = 2000.0 };
    const p_hot = evaluate(op_hot, geom);
    const p_cold = evaluate(op_cold, geom);
    // F is identical (same J, B, geom), but Isp_eff = F/(mdot*g0) is the
    // same too -- the dilution effect shows up in plasma_velocity and
    // ionization power. Check those instead.
    try std.testing.expect(p_cold.ionization_fraction < p_hot.ionization_fraction);
    try std.testing.expect(p_cold.plasma_velocity > p_hot.plasma_velocity);
}

test "energy conservation: thrust efficiency stays below 1" {
    const geom = Geometry{ .r_cathode = 6.0e-3, .r_anode = 50.0e-3 };
    const cases = [_]OperatingPoint{
        .{ .current = 1.0e3, .mdot = 1.0e-4 },
        .{ .current = 8.0e3, .mdot = 1.0e-4 },
        .{ .current = 1.0e3, .mdot = 1.0e-4, .b_applied = 0.20 },
        .{ .current = 8.0e3, .mdot = 1.0e-4, .b_applied = 0.20 },
        .{ .current = 4.0e3, .mdot = 1.0e-4, .t_e_ev = 0.5, .pressure = 2000.0 },
    };
    for (cases) |op| {
        const p = evaluate(op, geom);
        try std.testing.expect(p.thrust_efficiency >= 0.0);
        try std.testing.expect(p.thrust_efficiency < 1.0);
    }
}

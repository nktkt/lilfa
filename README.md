# lilfa

A lithium-vapor MPD thruster (LiLFA-class) simulator: a 0-D algebraic
performance model coupled to a quasi-1D Euler solver with a Laval nozzle
and a `j x B` body force. Written in Zig.

## Build

```sh
zig build run     # default operating point (2 kA, 0.1 g/s Li, 50% wall loss)
zig build test    # unit tests
zig build run -- --help    # full option list
```

Pinned to Zig 0.15.2.

### CLI overrides

The 1-D demo accepts `--key=value` overrides without recompilation:

```sh
zig build run -- --current=4000 --bz=0.1 --walls=0.7
zig build run -- --joule=0                  # adiabatic Laval expansion
zig build run -- --walls=0 --joule=200      # over-driven, T explodes
zig build run -- --te=0.5 --pressure=2000   # cold-plasma 0-D survey too
```

The 0-D survey always prints a fixed multi-current sweep; CLI flags
configure the 1-D demo's operating point and loss model.

## Model

Coaxial geometry (cathode radius `r_c`, anode radius `r_a`). Singly-ionized
lithium vapor at mass flow rate `mdot`. Both self-field and applied-field
modes are supported; setting `b_applied = 0` recovers pure self-field.

Self-field thrust (Maecker, 1955):

```
F_self = (mu0 / 4*pi) * J^2 * (ln(r_a/r_c) + 3/4)
```

Applied-field swirl thrust (Tikhonov / Krulle scaling):

```
F_applied = k_swirl * J * B_z * r_anode      (k_swirl ~ 0.5)
F_total   = F_self + F_applied
```

Ionization fraction `alpha` is solved from the Saha equation given
`(T_e, p)`:

```
n_h        = p / (k_B T_e)                            (ideal gas)
K(T)       = (2 g_i/g_n) (m_e k_B T / 2 pi hbar^2)^(3/2) exp(-eps_i / k_B T)
alpha^2 / (1 - alpha) = K(T) / n_h
```

Only the ionized stream `alpha * mdot` carries EM-driven momentum, so

```
u_plasma = F / (alpha * mdot)
P_kin    = F^2 / (2 * alpha * mdot)
P_ion    = alpha * mdot * eps_i / m_Li
```

Voltage is *derived* from energy conservation:

```
P_in = J * V_floor + P_kin + P_ion
V    = P_in / J
```

so the back-EMF is emergent and `eta_t = P_kin / P_in < 1` by construction.
Effective specific impulse `Isp_eff = F / (mdot * g0)` uses the *total*
mass flow — neutrals dilute the jet even when not accelerated.

The onset parameter `J^2 / mdot` is reported so you can see when the
simple Maecker scaling leaves the physical regime (lithium reaches a few
10^10 A^2 s/kg before erosion onset).

## Quasi-1D simulation

`src/sim1d.zig` solves the quasi-1D Euler equations along the channel axis
with variable cross-section `A(z)`:

```
d/dt (rho A)    + d/dz (rho u A)         = 0
d/dt (rho u A)  + d/dz ((rho u^2 + p) A) = p * dA/dz + f_em * A
d/dt (E A)      + d/dz ((E + p) u A)     = f_em * u * A
```

Spatial discretization is cell-centered finite volume with the **HLL**
approximate Riemann solver at interfaces; time integration is forward Euler
with a CFL-limited step. The body force `f_em(z)` is a Gaussian whose
integral reproduces the 0-D total thrust.

In addition to the body-force term, the energy equation accepts:

- An **ohmic Joule-heating** source `P_joule = J * V_floor` distributed
  along the same Gaussian as `f_em`.
- A **bremsstrahlung** sink `P_brem = 1.69e-38 * n_e^2 * sqrt(T_eV)`
  computed per cell from the local Saha ionization fraction.
- A phenomenological **wall-loss fraction** in `[0, 1]` that diverts a
  user-specified portion of the Joule power directly to the wall before
  it reaches the plasma. Real MPD thrusters lose 30-60% of input power
  this way (electrode heating, line radiation, edge cooling).

Each cell reports its local **Saha ionization fraction** `alpha(T, n_h)`
as a diagnostic.

The default demo runs the Laval nozzle around the 2 kA self-field operating
point three times to show the loss budget:

- **Cold (P_joule = 0):** supersonic expansion cools the plasma from
  ~25,000 K to ~4,600 K; `alpha` drops from 1.000 to ~0.96 near the exit
  (frozen-flow recombination).
- **Naive (P_joule = 50 kW, wall_loss = 0):** all ohmic dissipation enters
  the plasma; T spikes to ~240,000 K and Mach number is held near unity
  by Rayleigh-style thermal choking. This is the canonical "no losses
  modeled" failure mode.
- **Realistic (P_joule = 50 kW, wall_loss = 50%):** half of the ohmic
  power exits via the wall; T peaks at ~100,000 K and the flow still
  reaches M ≈ 1.8 at exit — closer to measured LiLFA performance.

In all three runs bremsstrahlung is computed but is numerically tiny
(~10^2 W/m^3) compared with Joule heating (~10^8 W/m^3) — the rigorous
radiative channel doesn't dominate at MPD temperatures, which is why
wall conduction matters.

Conservation checks reported every run:
- Mass flux `rho * u * A` is constant along z within HLL numerical
  diffusion.
- The integrated body force matches the change in momentum flux
  `[(rho u^2 + p) A]_exit - inlet - integral(p * dA)`.

Inlet boundary is Dirichlet at a user-specified Mach number; outlet is
zero-gradient (assumes supersonic outflow). The subsonic Dirichlet BC
slightly over-specifies the inflow and lets `mdot` drift by a few percent
in steady state — a known artifact of the simple ghost-cell approach.

## Files

- `src/main.zig` — 0-D algebraic model + entry point.
- `src/sim1d.zig` — quasi-1D Euler solver.
- `build.zig`, `build.zig.zon` — standard Zig project files.

## Reference

Maecker, H. (1955). *Plasmaströmungen in Lichtbögen infolge eigenmagnetischer
Kompression.* Z. Physik 141, 198.

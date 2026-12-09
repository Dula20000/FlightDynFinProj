# ASE 367K Term Project, Option 2: TREL rocket in atmospheric turbulence

This is a MATLAB 6-DOF Monte Carlo simulation that answers the Acme Rocket Company question: does the TREL rocket reach 35 km when launched from midfield at Darrell K Royal-Texas Memorial Stadium, and where does it get there, once Dryden turbulence and manufacturing tolerances are included?

The code uses base MATLAB only, with no toolboxes. It also runs unchanged in GNU Octave 8, which is how the numbers in `results/` were produced.

## How to run

```matlab
run_all            % everything: parts a, b, c (the Monte Carlo takes a while)
```

You can also run the parts one at a time from the repository root:

| Script | What it does |
|---|---|
| `scripts/part_a_dryden.m` | Part (a). Builds the six gust signals (u, v, w, p, q, r), checks their RMS values and power spectra against Dryden theory, and shows that the Euler-Maruyama filters blow up at rocket speeds while the exact form does not. |
| `scripts/run_nominal.m` | Flies the nominal vehicle (no tolerances, no turbulence) for both mass layouts, prints CG, CP, static margin and engine data, and plots the time histories. |
| `scripts/part_b_turbulence_levels.m` | Part (b). Plots turbulence intensity and scale length against altitude for each severity, and gust angle of attack and gust bandwidth against altitude and speed. Overlays the nominal trajectory. |
| `scripts/part_c_monte_carlo.m` | Part (c). Runs every Monte Carlo case in 50-flight chunks that can be resumed, then calls `part_c_analysis.m`. |
| `scripts/part_c_analysis.m` | Computes P(reach 35 km) with 95% Wilson intervals, the 35 km crossing footprint and 95% ellipses, and the summary CSV. |

Figures go to `results/figures/` and tables to `results/`.

## Model summary

**Vehicle (Figure 1 and the mass table).** Total length is 8.0 m: a 1.2 m ogive nose, a 6.0 m body of 0.4 m diameter, and a 0.8 m engine section with a 0.25 m nozzle exit. There are four trapezoidal fins with a 0.8 m root chord, a 0.7 m tip chord and 0.8 m tip-to-tip span (0.2 m exposed semi-span), with the root leading edge 1.2 m ahead of the aft end of the body. The 21 lumped masses add up to 439 kg.

**Propulsion.** The engine gives 15.5 kN at sea level, has an exit-to-throat area ratio of 25, and is perfectly expanded at sea level (p_e = 101,325 Pa). The exit Mach number comes from the area ratio, and the exhaust velocity comes from isentropic expansion using gamma, chamber temperature and molar mass. Then mdot = T_sl / V_e, and the thrust at altitude is T(h) = mdot V_e + (p_e - p_a(h)) A_e. The 120 kg (4.2 m) and 70 kg (2.3 m) masses are taken as the oxidiser and fuel loads, which gives 190 kg of propellant and a burn time of about 35 s. Mass, CG and inertia all change with the propellant fraction.

**Aerodynamics (Barrowman).** The nose contributes CN_alpha = 2 at 0.466 L_n. The fins use the Barrowman four-fin term with body interference, and their CP is placed with the Barrowman formula. A compressibility factor keeps the low aspect-ratio fin slope physical through Mach 3.5 (lifting-line with beta below Mach 1, Ackeret capped at the slender-wing limit above). A Jorgensen body crossflow term covers large angles of attack. Pitch, yaw and roll damping come from the Barrowman/OpenRocket sum of CN_alpha_i (x_i - x_cg)^2, and jet damping is included. Zero-lift drag follows a Mach table typical of slender finned sounding rockets.

**Dynamics.** Full 6-DOF in an Earth-centred inertial frame, with quaternion attitude, J2 gravity on the WGS-84 ellipsoid, a co-rotating US Standard Atmosphere 1976, and a 10 m launch rail fixed to the rotating Earth. The rail points 86 deg up toward the east.

**Turbulence (MIL-F-8785C Dryden).** Below 1000 ft the low-altitude laws apply (W20 = 15, 30 or 45 kt). Above 2000 ft the scale length is 1750 ft and the intensity comes from the MIL-HDBK-1797 exceedance chart (1e-2, 1e-3 and 1e-5 for light, moderate and severe). Between the two the values are blended linearly, and above 80 kft they taper to zero at 100 kft. The rotary filters use the fin span as the reference span b. Gusts are subtracted from the air-relative velocity and body rates.

**Numerics (as the tips deck advises).**

* All six gust states use the exact transition and covariance of the linear SDE over each step. For q_g and r_g, (w_g, z) is propagated jointly, which keeps the stationary variance correct for any step size (part a verifies this).
* The stiff damping moments are integrated with their exact exponential solution in a Strang split around an RK4 step for the rest of the dynamics.
* The time step is 0.01 s.

## Monte Carlo inputs

| Quantity | Distribution |
|---|---|
| Every Figure 1 dimension | nominal +- 2 mm, uniform |
| Every mass location | nominal +- 2 mm, uniform |
| Every lumped mass | nominal +- 0.1 kg, uniform |
| Exhaust gamma | U[1.18, 1.24] |
| Chamber temperature | U[3000, 3300] K |
| Exhaust molar mass | U[21, 24] kg/kmol |
| Drag scale factor | U[0.9, 1.1] |
| Rail elevation and azimuth | nominal +- 0.5 deg, uniform |
| Turbulence | independent Dryden realisation per flight, one case per severity |

## Results (1,700 flights, `results/part_c_summary.csv`)

| Mass table read from | Turbulence | Flights | P(reach 35 km) [95% CI] | Mean 35 km point from pad | 1-sigma scatter (E, N) |
|---|---|---|---|---|---|
| aft (as written) | none to severe | 700 | 0 [0, 0.019 per case] | not reached | all flights tumble, max altitude 1.0 km |
| nose | none | 100 | 1.00 [0.963, 1] | 7.16 km E, 0.01 km S | 0.50, 0.04 km |
| nose | light | 300 | 1.00 [0.987, 1] | 7.24 km E, 0.08 km S | 0.86, 0.82 km |
| nose | moderate | 300 | 1.00 [0.987, 1] | 7.27 km E, 0.07 km S | 1.29, 1.59 km |
| nose | severe | 300 | 1.00 [0.987, 1] | 7.32 km E, 0.03 km S | 2.00, 2.44 km |

The stable vehicle reaches 35 km about 57 s after liftoff, near 30.283 N, 97.657 W. That is roughly 7.2 km east of the stadium, which follows from the 86 deg eastward rail. Turbulence hardly moves the mean point, but the scatter grows from about 0.5 km with tolerances alone to a 95% radius of about 5.6 km in severe turbulence. Almost all of that dispersion is created in the first few kilometres of flight, where the rocket is slow and the gust angle of attack is largest (figure b3).

## Important finding: the brief's mass layout is statically unstable

If the mass table is read as written (stations measured from the aft end), the CG sits 3.33 m from the aft end. The Barrowman CP is at 4.07 m. The static margin is therefore -1.85 calibres at liftoff and -2.17 at burnout, so the rocket weathercocks into a tumble right after leaving the rail. The Monte Carlo is run for that layout and also for a sensitivity case that reads the same table from the nose tip. That case gives +1.49 to +1.81 calibres of stable margin. `rocket_params('aft')` and `rocket_params('nose')` switch between the two.

## Other assumptions worth stating in the report

* The brief over-determines the engine. If the nozzle exit is 0.25 m with an area ratio of 25 and perfect expansion at sea level, the chamber pressure is about 27.6 MPa. With a choked throat that would give far more than 15.5 kN. The model follows the tips deck instead: it takes T(0), A_e and p_e as given and gets mdot from V_e. The resulting sea-level Isp of about 295 s is high for LOX/ethanol, because of that very high implied pressure ratio.
* There is no mean wind, only turbulence, as the brief asks. A mean wind profile can be added in `rocket_deriv.m` next to the gust term.
* The tank CG does not move as propellant drains, there is no slosh, and the thrust has no misalignment.

## File layout

```
run_all.m
scripts/   part_a_dryden, run_nominal, part_b_turbulence_levels,
           part_c_monte_carlo, part_c_analysis, mc_chunk
src/       rocket_params, sample_params, build_vehicle, mass_state,
           aero_loads, atmos_us76, dryden_scales, dryden_step,
           rocket_deriv, simulate_flight, run_mc, geodesy/quaternion helpers
results/   figures/, mc_chunks/, part_c_summary.csv, nominal_*.mat
```

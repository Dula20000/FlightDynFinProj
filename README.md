# ASE 367K Term Project, Option 2: TREL rocket in atmospheric turbulence

This is a MATLAB simulation of the TREL rocket launched from midfield at Darrell K Royal-Texas Memorial Stadium (30.28 N). It runs Monte Carlo cases with Dryden turbulence and the manufacturing tolerances from the brief, and reports where the rocket is at apogee and how high it gets.

The baseline model is the 2-D longitudinal model the course asks for. It flies in the east-west vertical plane with pitch dynamics and Coriolis. A full 3-D model on a rotating WGS-84 Earth is included as an extension. With its lateral inputs removed, the 3-D model reproduces the 2-D result.

The code uses base MATLAB only, with no toolboxes, and also runs in GNU Octave 8. The numbers in `results/` were produced with Octave.

## How to run

```matlab
run_all            % everything: parts a, b, c (the Monte Carlo takes a while)
```

You can also run the parts one at a time from the repository root:

| Script | What it does |
|---|---|
| `scripts/part_a_dryden.m` | Part (a). Builds the six gust signals (u, v, w, p, q, r), checks their RMS values and spectra against Dryden theory, and shows that the Euler-Maruyama filters blow up at rocket speeds while the exact form does not. |
| `scripts/run_nominal.m` | Prints the vehicle, engine and stability numbers. Flies the nominal 2-D trajectory and checks it against the 3-D model with the lateral inputs removed. |
| `scripts/part_b_turbulence_levels.m` | Part (b). Plots turbulence intensity and scale length against altitude for each severity, and gust angle of attack and bandwidth against altitude and speed, along the nominal flight. |
| `scripts/part_c_monte_carlo.m` | Part (c). Runs all Monte Carlo cases in resumable 50-flight chunks, then calls `part_c_analysis.m`. |
| `scripts/part_c_analysis.m` | Makes the histograms of lateral position and altitude at apogee (mean and 95% bounds), the joint distribution, the 3-D scatter, and `results/part_c_summary.csv`. |

## Model (with the Canvas updates applied)

**Geometry (Figure 1).** The rocket is 8.0 m long: a 1.2 m tangent-ogive nose, a 6.0 m body of 0.4 m diameter, and a 0.8 m engine section. It has four trapezoidal fins with a 0.8 m root chord and a 0.7 m tip chord. Figure 1 dimensions the fins at 45 deg, so the tip-to-tip span is 0.8·√2 = 1.131 m, which gives a 0.366 m exposed semi-span. The root leading edge is 1.2 m ahead of the end of the body.

**Mass (brief table, measured from the aft end).** The 21 point masses add up to 439 kg. The fuel is the 70 kg mass at 2.3 m and the oxidiser is the 120 kg mass at 4.2 m. Both drain in proportion to the mass flow, so mass, CG and Iyy (point masses) all change during the burn:

* CG moves from 3.33 m to 3.20 m from the aft end.
* Iyy drops from 1393 to 1224 kg m².

**Engine (Canvas nozzle update).** Inputs: exit diameter 15.4 cm, throat diameter 8.1 cm (area ratio 3.615), gamma 1.23, molar mass 23 g/mol, chamber temperature 2800 K, exit pressure 101,325 Pa. Solving the isentropic and choked-flow relations gives:

| Quantity | Value |
|---|---|
| Exit Mach | 2.584 |
| Chamber pressure | 2.133 MPa |
| Exhaust velocity | 2168 m/s |
| Mass flow | 7.148 kg/s |
| Thrust (check against the 15.5 kN spec) | 15.50 kN |
| Isp | 221 s at sea level, 248 s in vacuum |
| Burn time (190 kg propellant) | 26.6 s |

At altitude the thrust is T(h) = mdot V_e + (p_e - p_a(h)) A_e.

**Aerodynamics (Barrowman).** The nose contributes CN_alpha = 2 at 0.466 L_n. The four fins (with body interference) contribute CN_alpha = 8.57. Together they put the CP 2.86 m from the aft end, so the static margin is **+1.19 calibres at liftoff and +0.86 calibres at burnout**.

* A compressibility factor keeps the low aspect-ratio fin slope physical up to Mach 3.
* Pitch damping is the Barrowman/OpenRocket sum of CN_alpha,i (x_i - x_cg)², with jet damping added.
* Drag is the component build-up of Barrowman (1967) as written in the OpenRocket technical documentation (Niskanen 2013, section 3.4). It covers skin friction with compressibility and roughness, nose pressure drag, fin leading-edge and trailing-edge drag, and base drag reduced by the nozzle exit area while the engine burns. That gives CD of about 0.37 subsonic, a peak of 0.61 near Mach 1.2, and 0.40 at Mach 3. A ±10% scale factor on it is part of the Monte Carlo.

**2-D dynamics (`src/simulate_2d.m`).**

* States: east position, altitude, east and up velocity, pitch angle and pitch rate.
* Gravity falls off with altitude, and the local value includes the centrifugal term.
* The in-plane Coriolis acceleration is a_E = -2 ω_E cos(lat) v_U. Vertical velocity pushes the rocket west, about 200 m by apogee. The Eötvös term a_U = 2 ω_E cos(lat) v_E is also kept (it is tiny).
* The launch rail is 10 m long and vertical, with a ±0.5 deg tilt.

**3-D dynamics (`src/simulate_flight.m`).** This is a quaternion 6-DOF in an Earth-centred inertial frame, with J2 gravity, WGS-84 geodesy and a co-rotating atmosphere. With the v, p and r gusts and the north rail tilt switched off, it gives the same apogee as the 2-D model to within 1 m in altitude and 2 m east (24.574 km vs 24.575 km).

**Turbulence (MIL-F-8785C Dryden, `src/dryden_scales.m`, `src/dryden_step.m`).**

* Below 1000 ft the low-altitude laws apply (W20 = 15, 30 or 45 kt).
* Above 2000 ft the scale length is 1750 ft and the intensity comes from the MIL-HDBK-1797 exceedance chart (1e-2, 1e-3 and 1e-5 for light, moderate and severe).
* Between the two the values are blended linearly, and above 80 kft they taper to zero at 100 kft.
* The q (and r) gusts use the rocket length as their length scale b, and p uses the fin span, as the course update specifies.

**Numerics (tips deck).**

* Every gust state uses the exact transition and covariance of its linear SDE over the step. For q_g and r_g, the gust and its filter state are propagated together, so the stationary variances are right for any step and the scheme cannot go unstable as V grows (part a checks this).
* Pitch damping uses the exact exponential solution in a Strang split around RK4.
* The step is 0.02 s. Halving it moves the apogee by less than 5 m.

## Monte Carlo inputs

| Quantity | Distribution |
|---|---|
| Every Figure 1 dimension | nominal ± 2 mm, uniform |
| Every mass location | nominal ± 2 mm, uniform |
| Every point mass | nominal ± 0.1 kg, uniform |
| Drag scale factor | U[0.9, 1.1] |
| Rail tilt from vertical | ±0.5 deg east (and north in 3-D), uniform |
| Turbulence | independent Dryden realisation per flight, one case per severity |

The nozzle values are the instructor's back-solved numbers, so they are held fixed and the mass flow stays exact.

## Results (`results/part_c_summary.csv`)

Nominal flight: burnout at 26.6 s at 9.3 km and Mach 2.32 (max q 109 kPa). Apogee is 24.57 km at 80 s, 202 m west of the stadium. **The rocket does not reach 35 km in any of the 1,300 Monte Carlo flights**, which matches the instructor's note that the realistic nozzle can keep it from getting there. None of the flights tumble: the total angle of attack stays below 10 deg while the dynamic pressure is above 1 kPa.

Position at apogee relative to the pad. The bounds are the 2.5th and 97.5th percentiles.

| Model | Turbulence | Flights | Apogee [km]: mean (95% bounds) | East at apogee [m]: mean (95% bounds) |
|---|---|---|---|---|
| 2-D | none (tolerances only) | 100 | 24.60 (22.86, 26.59) | -190 (-1064, 658) |
| 2-D | light | 300 | 24.66 (22.80, 26.59) | -221 (-1586, 1157) |
| 2-D | moderate | 300 | 24.41 (22.75, 26.52) | -189 (-2374, 1985) |
| 2-D | severe | 300 | 24.55 (22.73, 26.47) | -55 (-3065, 2824) |
| 3-D | moderate | 150 | 24.58 (22.77, 26.57) | -240 (-2182, 1862); north 1-sigma 1.45 km |
| 3-D | severe | 150 | 24.46 (22.58, 26.38) | -60 (-2850, 2934); north 1-sigma 1.80 km |

How to read it:

* The apogee spread (about ±1.9 km) comes almost entirely from the ±10% drag uncertainty. Turbulence barely changes it.
* The lateral spread is set by turbulence. Most of it builds up in the first few kilometres, where the rocket is slow, the gust angle of attack is largest (figure b3) and the stable rocket weathercocks into the gust.
* The ±0.5 deg rail tilt alone gives about ±0.9 km.
* The mean westward offset of about 200 m is the vertical-velocity Coriolis drift.
* In 3-D the north scatter comes out about 1.3 times larger than the east scatter. The roll and yaw gusts and the gyroscopic coupling exist only in 3-D, so this difference should be checked and defended in the report.

Figures: `c1_lateral_at_apogee_hist.png` and `c2_apogee_altitude_hist.png` are the required histograms with mean (solid) and 95% bounds (dashed). `c3_joint_apogee.png` is the joint lateral-altitude distribution. `c4_apogee_scatter_3d.png` is the 3-D scatter with mean and 95% ellipse.

## File layout

```
run_all.m
scripts/   part_a_dryden, run_nominal, part_b_turbulence_levels,
           part_c_monte_carlo, part_c_analysis, mc_chunk
src/       rocket_params, sample_params, build_vehicle, mass_state, aero_loads,
           atmos_us76, dryden_scales, dryden_step, simulate_2d, simulate_flight,
           rocket_deriv, run_mc, geodesy/quaternion/statistics helpers
results/   figures/, mc_chunks/, part_c_summary.csv, nominal.mat
```

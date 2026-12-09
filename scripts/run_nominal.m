%RUN_NOMINAL Nominal flight (no tolerances, no turbulence).
%   Prints the vehicle, engine and stability numbers, flies the 2-D model to
%   apogee, and checks that the 3-D model with its lateral inputs removed
%   recovers the 2-D result. Saves results/nominal.mat and figures c0.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
outdir = fullfile(here, '..', 'results');

P = rocket_params();
P.turb.severity = 'none';
veh = build_vehicle(P);
[m0, xcg0, ~, Iyy0] = mass_state(veh.M, 1);
[m1, xcg1, ~, Iyy1] = mass_state(veh.M, 0);
e = veh.eng;
fprintf('Vehicle: length %.2f m, liftoff %.1f kg, burnout %.1f kg\n', veh.L, m0, m1);
fprintf('  CG from aft %.3f m (full) -> %.3f m (empty); Iyy %.0f -> %.0f kg m^2\n', ...
        xcg0, xcg1, Iyy0, Iyy1);
fprintf('  fin semi-span %.3f m; Barrowman CNa nose %.2f, fins %.2f; CP %.3f m from aft\n', ...
        veh.fin_s, veh.CNa_nose, veh.CNa_fin, veh.x_cp0);
fprintf('  static margin %.2f cal (liftoff) -> %.2f cal (burnout)\n', ...
        (xcg0 - veh.x_cp0)/veh.d, (xcg1 - veh.x_cp0)/veh.d);
fprintf('Engine: eps %.3f, Me %.3f, p_c %.3f MPa, Ve %.0f m/s, mdot %.3f kg/s,\n', ...
        e.eps, e.Me, e.pt/1e6, e.Ve, e.mdot);
fprintf('  T_sl %.0f N, Isp %.1f s (SL) / %.1f s (vac), burn time %.2f s\n', ...
        e.T_sl, e.Isp_sl, e.Isp_vac, e.t_burn);

r2 = simulate_2d(P, struct('log_every', 5));
r3 = simulate_flight(P, struct('log_every', 5, 'planar', true));
fprintf('2-D nominal: apogee %.3f km at t = %.1f s, %.1f m east of the pad\n', ...
        r2.h_apo/1e3, r2.t_apo, r2.east_apo);
fprintf('3-D, lateral inputs off: apogee %.3f km at t = %.1f s, %.1f m east, %.1f m north\n', ...
        r3.h_apo/1e3, r3.t_apo, r3.east_apo, r3.north_apo);
i = find(r2.t >= r2.t_burn, 1);
fprintf('Burnout: h %.2f km, V %.0f m/s, Mach %.2f; max q %.1f kPa\n', ...
        r2.h(i)/1e3, r2.V(i), r2.mach(i), r2.max_qbar/1e3);
res = r2;
save('-v7', fullfile(outdir, 'nominal.mat'), 'P', 'res', 'r3');

fig = figure('Position', [100 100 1000 600]);
subplot(2,3,1); plot(r2.t, r2.h/1e3, 'k', r3.t, (r3.h - P.launch.h)/1e3, 'r--', 'LineWidth', 1.5);
grid on; xlabel('t [s]'); ylabel('altitude [km]'); legend('2-D', '3-D planar', 'Location', 'southeast');
subplot(2,3,2); plot(r2.t, r2.mach, 'k', 'LineWidth', 1.5); grid on; xlabel('t [s]'); ylabel('Mach');
subplot(2,3,3); plot(r2.t, rad2deg(r2.theta), 'k', 'LineWidth', 1.5); grid on;
xlabel('t [s]'); ylabel('pitch angle \theta [deg]');
subplot(2,3,4); plot(r2.t, r2.qbar/1e3, 'k', 'LineWidth', 1.5); grid on;
xlabel('t [s]'); ylabel('dynamic pressure [kPa]');
subplot(2,3,5); plot(r2.t, r2.m, 'k', 'LineWidth', 1.5); grid on; xlabel('t [s]'); ylabel('mass [kg]');
subplot(2,3,6); plot(r2.t, r2.xcg, 'k', r2.t, r2.xcp, 'r--', 'LineWidth', 1.5); grid on;
xlabel('t [s]'); ylabel('from aft [m]'); legend('CG', 'CP', 'Location', 'best');
save_fig(fig, 'c0_nominal_flight');

fig = figure('Position', [100 100 600 450]);
plot(r2.xE, r2.h/1e3, 'k', 'LineWidth', 1.5); hold on;
plot(-r3.t*0 + nan, nan);                % keeps the legend order in Octave
grid on; xlabel('east of pad [m]'); ylabel('altitude [km]');
title('Nominal trajectory: the vertical-velocity Coriolis term pushes it west');
save_fig(fig, 'c0_nominal_trajectory');

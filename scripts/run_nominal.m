%RUN_NOMINAL Nominal (no tolerance) flights for both mass layouts, with and
%without turbulence. Saves results/nominal_<layout>.mat and time-history plots.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
outdir = fullfile(here, '..', 'results');

layouts = {'aft', 'nose'};
for k = 1:2
    P = rocket_params(layouts{k});
    P.turb.severity = 'none';
    P.sim.stop_at_target = false;          % fly on to apogee
    veh = build_vehicle(P);
    [m0, xcg0] = mass_state(veh.M, 1); [m1, xcg1] = mass_state(veh.M, 0);
    fprintf('\n=== Mass table measured from the %s ===\n', layouts{k});
    fprintf('  length %.2f m, liftoff mass %.1f kg, burnout mass %.1f kg\n', veh.L, m0, m1);
    fprintf('  CG from aft: %.3f m (full), %.3f m (empty)\n', xcg0, xcg1);
    fprintf('  Barrowman CP from aft: %.3f m (CNa nose %.2f, fins %.2f)\n', ...
            veh.x_cp0, veh.CNa_nose, veh.CNa_fin);
    fprintf('  static margin: %.2f cal (full), %.2f cal (empty)\n', ...
            (xcg0 - veh.x_cp0)/veh.d, (xcg1 - veh.x_cp0)/veh.d);
    e = veh.eng;
    fprintf('  engine: Me %.2f, p_c %.1f MPa, Ve %.0f m/s, mdot %.2f kg/s, t_b %.1f s, Isp %.0f s (SL) / %.0f s (vac)\n', ...
            e.Me, e.pt/1e6, e.Ve, e.mdot, e.t_burn, e.Isp_sl, e.Isp_vac);
    res = simulate_flight(P, struct('log_every', 10));
    fprintf('  result: %s, max altitude reached %.1f km, reached 35 km: %d\n', ...
            res.event, max(res.h)/1e3, res.reached);
    if res.reached
        fprintf('  35 km at t = %.1f s, %.2f km E, %.2f km N of the pad (%.5f N, %.5f E)\n', ...
                res.t35, res.east35, res.north35, res.lat35, res.lon35);
    end
    save('-v7', fullfile(outdir, ['nominal_' layouts{k} '.mat']), 'P', 'res');

    fig = figure('Position', [100 100 1000 600]);
    subplot(2,3,1); plot(res.t, (res.h - P.launch.h)/1e3, 'k', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('altitude AGL [km]');
    subplot(2,3,2); plot(res.t, res.mach, 'k', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('Mach');
    subplot(2,3,3); plot(res.t, rad2deg(res.alpha), 'k', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('\alpha_{total} [deg]');
    subplot(2,3,4); plot(res.t, res.qbar/1e3, 'k', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('dynamic pressure [kPa]');
    subplot(2,3,5); plot(res.t, res.m, 'k', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('mass [kg]');
    subplot(2,3,6); plot(res.t, res.xcg, 'k', res.t, res.xcp, 'r--', 'LineWidth', 1.5); grid on;
    xlabel('t [s]'); ylabel('from aft [m]'); legend('CG', 'CP', 'Location', 'best');
    save_fig(fig, ['c0_nominal_' layouts{k}]);
end

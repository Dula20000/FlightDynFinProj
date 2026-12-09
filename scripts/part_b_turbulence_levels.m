%PART_B_TURBULENCE_LEVELS Part (b): turbulence level vs altitude and flight speed.
%   Parametric scheme used in the simulation:
%     * Severity class s in {light, moderate, severe} sets the low-altitude
%       wind W20 = 15/30/45 kt and the high-altitude exceedance probability
%       P = 1e-2 / 1e-3 / 1e-5 (MIL-HDBK-1797).
%     * Intensities sigma_u,v,w(h; s) and scale lengths L_u,v,w(h) come from
%       DRYDEN_SCALES (low-altitude laws below 1000 ft, chart above 2000 ft,
%       linear blend between, taper to zero from 80 kft to 100 kft).
%     * Flight speed V enters through the temporal bandwidth of each gust
%       component (a = V/L for u, v, w and pi V/(4b) for p, q) and through
%       the gust angle of attack sigma_alpha = atan(sigma_w / V) that the
%       vehicle actually sees.
%   This script plots those relations and overlays the nominal trajectory.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
ft = 0.3048;
b  = 0.8*sqrt(2);             % fin span (p gust); q gust uses the rocket length
sev = {'light', 'moderate', 'severe'};
col = [0.30 0.60 0.90; 0.95 0.60 0.10; 0.80 0.15 0.15];

%% Intensity and length scale vs altitude
h = [linspace(3, 610, 200), linspace(615, 36000, 400)];     % m AGL
sig_u = zeros(3, numel(h)); sig_w = sig_u; Lu = zeros(1, numel(h)); Lw = Lu;
for j = 1:3
    for i = 1:numel(h)
        S = dryden_scales(h(i), sev{j});
        sig_u(j,i) = S.sig_u; sig_w(j,i) = S.sig_w;
        if j == 1, Lu(i) = S.L_u; Lw(i) = S.L_w; end
    end
end

fig = figure('Position', [100 100 1000 420]);
subplot(1,3,1); hold on;
for j = 1:3, plot(sig_w(j,:), h/1e3, 'Color', col(j,:), 'LineWidth', 1.5); end
for j = 1:3, plot(sig_u(j,:), h/1e3, '--', 'Color', col(j,:), 'LineWidth', 1); end
grid on; xlabel('\sigma [m/s]'); ylabel('altitude AGL [km]');
legend(sev, 'Location', 'northeast'); title('RMS gust (solid w, dashed u, v)');
subplot(1,3,2); hold on;
for j = 1:3, plot(sig_w(j,:), h/1e3, 'Color', col(j,:), 'LineWidth', 1.5); end
for j = 1:3, plot(sig_u(j,:), h/1e3, '--', 'Color', col(j,:), 'LineWidth', 1); end
grid on; ylim([0 1]); xlabel('\sigma [m/s]'); title('Lowest 1 km');
subplot(1,3,3);
semilogx(Lu, h/1e3, 'k--', Lw, h/1e3, 'k', 'LineWidth', 1.5); grid on;
xlabel('scale length [m]'); legend('L_u = L_v', 'L_w', 'Location', 'southeast');
ylim([0 3]); title('Scale lengths');
save_fig(fig, 'b1_intensity_vs_altitude');

%% Speed dependence on an (h, V) grid, moderate turbulence
hg = linspace(10, 36000, 181);
Vg = linspace(20, 1100, 109);
SA = zeros(numel(hg), numel(Vg)); FC = SA; FP = SA;
for i = 1:numel(hg)
    S = dryden_scales(hg(i), 'moderate');
    SA(i,:) = atand(S.sig_w ./ Vg);                % gust angle of attack RMS [deg]
    FC(i,:) = Vg / (2*pi*S.L_w);                   % w_g corner frequency [Hz]
    FP(i,:) = pi*Vg/(4*b) / (2*pi);                % p_g, q_g corner frequency [Hz]
end

nomfile = fullfile(here, '..', 'results', 'nominal.mat');
haveNom = exist(nomfile, 'file') == 2;
if haveNom, Nm = load(nomfile); end

fig = figure('Position', [100 100 1000 420]);
subplot(1,2,1);
contourf(Vg, hg/1e3, log10(max(SA, 1e-3)), 30, 'LineStyle', 'none'); colorbar;
hold on; xlabel('airspeed V [m/s]'); ylabel('altitude [km]');
title('log_{10} \sigma_\alpha [deg], moderate');
if haveNom, plot(Nm.res.V, Nm.res.h/1e3, 'w', 'LineWidth', 2); end
subplot(1,2,2);
contourf(Vg, hg/1e3, log10(FC), 30, 'LineStyle', 'none'); colorbar;
hold on; xlabel('airspeed V [m/s]'); ylabel('altitude [km]');
title('log_{10} w_g corner frequency V/(2\pi L_w) [Hz]');
if haveNom, plot(Nm.res.V, Nm.res.h/1e3, 'w', 'LineWidth', 2); end
save_fig(fig, 'b2_level_vs_altitude_speed');

%% Turbulence seen along the nominal trajectory, all severities
if haveNom
    fig = figure('Position', [100 100 900 350]);
    hn = Nm.res.h; Vn = max(Nm.res.V, 1);
    sa = zeros(3, numel(hn));
    for j = 1:3
        for i = 1:numel(hn)
            S = dryden_scales(max(hn(i), 0), sev{j});
            sa(j,i) = atand(S.sig_w / Vn(i));
        end
    end
    subplot(1,2,1); hold on;
    for j = 1:3, plot(Nm.res.t, sa(j,:), 'Color', col(j,:), 'LineWidth', 1.5); end
    grid on; xlabel('time [s]'); ylabel('\sigma_\alpha [deg]'); legend(sev);
    title('Gust angle of attack along nominal flight'); ylim([0 5]);
    subplot(1,2,2); plot(Nm.res.t, Nm.res.V, 'k', 'LineWidth', 1.5); grid on;
    xlabel('time [s]'); ylabel('V [m/s]'); title('Nominal airspeed');
    save_fig(fig, 'b3_level_along_trajectory');
end

%% Table for the report
fprintf('Altitude   sigma_w light / moderate / severe [m/s]   L_w [m]\n');
for hq = [10 100 300 1000 3000 6000 10000 15000 20000 25000 30000]
    s = zeros(1,3);
    for j = 1:3, S = dryden_scales(hq, sev{j}); s(j) = S.sig_w; end
    fprintf('%7.0f m   %6.2f  %6.2f  %6.2f                  %7.1f\n', hq, s, S.L_w);
end

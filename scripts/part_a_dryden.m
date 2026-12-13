%PART_A_DRYDEN Part (a): Dryden turbulence model, verification and stability.
%   1. Generates the six gust components (u, v, w, p, q, r) for a fixed
%      flight condition and compares the sample statistics and power
%      spectral densities against the analytical Dryden forms.
%   2. Shows why the exact O-U transition is needed on the rocket: at high
%      airspeed the Euler-Maruyama form of the rotary gust filters diverges
%      for the same step size, while the exact form stays bounded.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
rng(367);

%% 1. Verification at a fixed condition
h_agl = 1000;            % m
V     = 150;             % m/s
bp    = 0.8*sqrt(2);     % fin span, length scale of the p gust [m]
bq    = 8.0;             % rocket length, length scale of the q and r gusts [m]
b     = [bp bq];
dt    = 0.01;  Tend = 1200;
S = dryden_scales(h_agl, 'moderate');
n = round(Tend/dt);
G.g = zeros(1,6); G.w_prev = 0; G.v_prev = 0;
X = zeros(n, 6);
for k = 1:n
    G = dryden_step(G, V, S, b, dt, 'exact');
    X(k,:) = G.g;
end
t = (1:n)'*dt;

aw = V/S.L_w; aq = pi*V/(4*bq); ar = pi*V/(3*bq);
sig_p = 0.954*S.sig_w/(S.L_w*bp^2)^(1/3);
sig_q = pi/(4*bq)*S.sig_w*sqrt(aw/(aw + aq));      % stationary RMS of q_g
sig_r = pi/(3*bq)*S.sig_v*sqrt((V/S.L_v)/((V/S.L_v) + ar));
theory = [S.sig_u S.sig_v S.sig_w sig_p sig_q sig_r];
sample = std(X(round(10/dt):end, :));
names = {'u_g [m/s]','v_g [m/s]','w_g [m/s]','p_g [rad/s]','q_g [rad/s]','r_g [rad/s]'};
fprintf('Dryden check at h = %.0f m AGL, V = %.0f m/s (moderate)\n', h_agl, V);
fprintf('  L_u = %.1f m, L_w = %.1f m\n', S.L_u, S.L_w);
for i = 1:6
    fprintf('  %-12s  theory RMS %.4g   sample RMS %.4g\n', names{i}, theory(i), sample(i));
end

fig = figure('Position', [100 100 900 700]);
for i = 1:6
    subplot(3,2,i); plot(t, X(:,i), 'LineWidth', 0.5); grid on;
    xlim([0 60]); ylabel(names{i});
    if i > 4, xlabel('time [s]'); end
end
save_fig(fig, 'a1_gust_time_histories');

% PSD comparison for the translational gusts (one-sided, Hz)
fs = 1/dt; nseg = 2^14;
fig = figure('Position', [100 100 900 350]);
Ls = [S.L_u S.L_v S.L_w]; sg = [S.sig_u S.sig_v S.sig_w];
for i = 1:3
    [f, Gx] = welch_psd(X(:,i), fs, nseg);
    a = V/Ls(i);
    Gth = 4*sg(i)^2*a ./ ((2*pi*f).^2 + a^2);
    subplot(1,3,i);
    loglog(f(2:end), Gx(2:end), 'Color', [0.6 0.6 0.6]); hold on;
    loglog(f(2:end), Gth(2:end), 'k', 'LineWidth', 1.5); grid on;
    xlabel('f [Hz]'); ylabel('PSD [(m/s)^2/Hz]'); title(names{i}(1:3));
    xlim([1e-3 fs/2]);
    if i == 1, legend('simulated', 'Dryden', 'Location', 'southwest'); end
end
save_fig(fig, 'a2_gust_psd');

%% 2. Exact versus Euler-Maruyama at rocket speeds
V2 = 1000; dt2 = 0.01; n2 = 300;
S2 = dryden_scales(15000, 'severe');
fprintf('\nAt V = %.0f m/s, b_p = %.2f m, h = %.2f s: a_p*h = %.2f (Euler needs < 2)\n', ...
        V2, bp, dt2, pi*V2/(4*bp)*dt2);
Ge.g = zeros(1,6); Ge.w_prev = 0; Ge.v_prev = 0; Gx = Ge;
Pe = zeros(n2,2); Px = Pe;
for k = 1:n2
    nk = randn(6,1);
    Ge = dryden_step(Ge, V2, S2, b, dt2, 'euler', nk);
    Gx = dryden_step(Gx, V2, S2, b, dt2, 'exact', nk);
    Pe(k,:) = Ge.g([4 5]); Px(k,:) = Gx.g([4 5]);
end
fig = figure('Position', [100 100 900 350]);
% The Euler roll gust grows by about 230 decades, more than a log axis can
% label legibly, so this panel plots the exponent on a linear axis.
subplot(1,2,1); plot((1:n2)*dt2, log10(abs(Pe(:,1)) + eps), 'r', (1:n2)*dt2, log10(abs(Px(:,1)) + eps), 'k');
grid on; xlabel('time [s]'); ylabel('log_{10} |p_g|, p_g in rad/s'); legend('Euler-Maruyama', 'exact', 'Location', 'northwest');
title('Roll gust, V = 1000 m/s');
subplot(1,2,2); semilogy((1:n2)*dt2, abs(Pe(:,2)) + eps, 'r', (1:n2)*dt2, abs(Px(:,2)) + eps, 'k');
ylim([1e-4 1]); set(gca, 'YTick', 10.^(-4:0), 'YMinorTick', 'off');
grid on; xlabel('time [s]'); ylabel('|q_g| [rad/s]'); title('Pitch gust, V = 1000 m/s');
save_fig(fig, 'a3_exact_vs_euler');
fprintf('  Euler |p_g| after %.1f s: %.3g rad/s, exact: %.3g rad/s\n', n2*dt2, abs(Pe(end,1)), abs(Px(end,1)));

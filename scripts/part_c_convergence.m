%PART_C_CONVERGENCE Convergence of the Monte Carlo statistics with sample size.
%   Plots the running mean and the running 95% bounds of the apogee
%   altitude and of the east position at apogee for the 2-D severe case,
%   to show that the chosen number of flights is enough.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
D = load(fullfile(here, '..', 'results', 'part_c_merged.mat'));
R = D.C.m2d_severe;
q = {R.h_apo/1e3, 'apogee altitude [km]'; R.east_apo/1e3, 'east at apogee [km]'};
fig = figure('Position', [100 100 1000 380]);
for k = 1:2
    y = q{k,1}; n = numel(y); N = (20:n)';
    m = zeros(size(N)); lo = m; hi = m; se = m;
    for i = 1:numel(N)
        yi = y(1:N(i));
        m(i) = mean(yi); b = pct(yi, [2.5 97.5]); lo(i) = b(1); hi(i) = b(2);
        se(i) = std(yi)/sqrt(N(i));
    end
    subplot(1,2,k);
    hm = plot(N, m, '-', 'Color', [0 0 0], 'LineWidth', 2.5); hold on;
    hc = plot(N, m + 1.96*se, '-', 'Color', [0 0.3 0.85], 'LineWidth', 2);
    plot(N, m - 1.96*se, '-', 'Color', [0 0.3 0.85], 'LineWidth', 2);
    hb = plot(N, lo, '-', 'Color', [0.8 0 0], 'LineWidth', 2.5);
    plot(N, hi, '-', 'Color', [0.8 0 0], 'LineWidth', 2.5);
    grid on; xlabel('number of flights N', 'FontSize', 13); ylabel(q{k,2}, 'FontSize', 13);
    set(gca, 'FontSize', 12, 'LineWidth', 1);
    % Line key is given in the report caption: black mean, blue 95% CI of
    % the mean, red 2.5 and 97.5 percentiles.
    title('Severe turbulence', 'FontSize', 13);
    fprintf('%s: N = %d, mean %.3f +- %.3f (95%% CI), bounds [%.3f, %.3f]\n', ...
            q{k,2}, n, m(end), 1.96*se(end), lo(end), hi(end));
end
save_fig(fig, 'c5_convergence');

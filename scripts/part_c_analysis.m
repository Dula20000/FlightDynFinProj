%PART_C_ANALYSIS Part (c): apogee statistics from the Monte Carlo chunks.
%   Loads every chunk in results/mc_chunks, merges them by case, and reports
%   for each model and turbulence severity:
%     * P(reach 35 km) with a 95% Wilson confidence interval
%     * apogee altitude: mean and 95% bounds (2.5th and 97.5th percentiles)
%     * lateral (east) position at apogee: mean and 95% bounds
%     * for the 3-D runs, the east/north scatter with its 95% ellipse
%   Writes results/part_c_summary.csv and figures c1 to c4.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
cdir = fullfile(here, '..', 'results', 'mc_chunks');
files = dir(fullfile(cdir, '*.mat'));
if isempty(files), error('No Monte Carlo chunks found in %s', cdir); end

sevs = {'none', 'light', 'moderate', 'severe'};
col = [0.45 0.45 0.45; 0.30 0.60 0.90; 0.95 0.60 0.10; 0.80 0.15 0.15];
C = struct();
for f = 1:numel(files)
    D = load(fullfile(cdir, files(f).name));
    R = D.R; key = ['m' R.model '_' R.severity];
    if ~isfield(C, key), C.(key) = R;
    else
        fn = fieldnames(R);
        for k = 1:numel(fn)
            if size(R.(fn{k}), 1) == R.N && ~ischar(R.(fn{k}))
                C.(key).(fn{k}) = [C.(key).(fn{k}); R.(fn{k})];
            end
        end
        C.(key).N = C.(key).N + R.N;
    end
end

%% Summary table
csv = fullfile(here, '..', 'results', 'part_c_summary.csv');
fid = fopen(csv, 'w');
fprintf(fid, ['model,severity,N,P_reach35,CI95_low,CI95_high,' ...
    'apogee_mean_km,apogee_p2.5_km,apogee_p97.5_km,apogee_std_km,' ...
    'east_mean_m,east_p2.5_m,east_p97.5_m,east_std_m,north_mean_m,north_std_m,t_apo_mean_s\n']);
fprintf('\n%-3s %-9s %4s %7s | %-27s | %-30s\n', 'mdl', 'severity', 'N', 'P(35)', ...
        'apogee km: mean [95%]', 'east at apogee m: mean [95%]');
mdls = {'2d', '3d'};
for im = 1:2
    for j = 1:4
        key = ['m' mdls{im} '_' sevs{j}];
        if ~isfield(C, key), continue; end
        R = C.(key); n = R.N;
        [p, lo, hi] = wilson(sum(R.reached), n);
        ha = R.h_apo/1e3; ea = R.east_apo;
        hb = pct(ha, [2.5 97.5]); eb = pct(ea, [2.5 97.5]);
        fprintf('%-3s %-9s %4d %7.3f | %6.2f [%6.2f, %6.2f]     | %7.0f [%7.0f, %7.0f]\n', ...
                mdls{im}, sevs{j}, n, p, mean(ha), hb, mean(ea), eb);
        fprintf(fid, '%s,%s,%d,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.3f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.2f\n', ...
                mdls{im}, sevs{j}, n, p, lo, hi, mean(ha), hb, std(ha), mean(ea), eb, std(ea), ...
                mean(R.north_apo), std(R.north_apo), mean(R.t_apo));
    end
end
fclose(fid);
fprintf('Summary written to %s\n', csv);

%% c1 / c2: histograms of lateral position and altitude at apogee (2-D)
quant = {'east_apo', 1e-3, 'east of pad at apogee [km]', 'c1_lateral_at_apogee_hist';
         'h_apo',    1e-3, 'apogee altitude above pad [km]', 'c2_apogee_altitude_hist'};
for qi = 1:2
    fig = figure('Position', [100 100 1000 700]);
    for j = 1:4
        key = ['m2d_' sevs{j}];
        if ~isfield(C, key), continue; end
        y = C.(key).(quant{qi,1}) * quant{qi,2};
        subplot(2,2,j);
        [cnt, ctr] = hist(y, 25);
        bar(ctr, cnt, 1, 'FaceColor', col(j,:), 'EdgeColor', 'w');
        hold on; yl = [0 1.1*max(cnt)];
        b = pct(y, [2.5 97.5]);
        plot(mean(y)*[1 1], yl, 'k-', 'LineWidth', 2);
        plot(b(1)*[1 1], yl, 'k--', 'LineWidth', 1.5);
        plot(b(2)*[1 1], yl, 'k--', 'LineWidth', 1.5);
        ylim(yl); grid on; xlabel(quant{qi,3}); ylabel('flights');
        title(sprintf('%s (N = %d): mean %.2f, 95%% [%.2f, %.2f]', sevs{j}, numel(y), mean(y), b));
    end
    save_fig(fig, quant{qi,4});
end

%% c3: joint lateral-altitude distribution at apogee (2-D)
fig = figure('Position', [100 100 700 500]); hold on; leg = {};
for j = 1:4
    key = ['m2d_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key);
    plot(R.east_apo/1e3, R.h_apo/1e3, '.', 'Color', col(j,:), 'MarkerSize', 9);
    leg{end+1} = sevs{j}; %#ok<SAGROW>
end
for j = 1:4
    key = ['m2d_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key);
    if R.N > 3, ellipse95(R.east_apo/1e3, R.h_apo/1e3, col(j,:)); end
end
grid on; xlabel('east of pad at apogee [km]'); ylabel('apogee altitude [km]');
legend(leg, 'Location', 'best'); title('Joint distribution at apogee (2-D), 95% ellipses');
save_fig(fig, 'c3_joint_apogee');

%% c4: 3-D apogee scatter (east, north) with 95% ellipse
have3d = false;
fig = figure('Position', [100 100 700 600]); hold on; leg = {};
for j = 1:4
    key = ['m3d_' sevs{j}];
    if ~isfield(C, key), continue; end
    have3d = true; R = C.(key);
    plot(R.east_apo/1e3, R.north_apo/1e3, '.', 'Color', col(j,:), 'MarkerSize', 9);
    leg{end+1} = sprintf('%s (N = %d)', sevs{j}, R.N); %#ok<SAGROW>
end
for j = 1:4
    key = ['m3d_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key);
    ellipse95(R.east_apo/1e3, R.north_apo/1e3, col(j,:));
    plot(mean(R.east_apo)/1e3, mean(R.north_apo)/1e3, '+', 'Color', col(j,:), ...
         'MarkerSize', 14, 'LineWidth', 2);
end
plot(0, 0, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 9);
axis equal; grid on; xlabel('east of pad [km]'); ylabel('north of pad [km]');
if have3d
    legend(leg, 'Location', 'best');
    title('3-D model: position at apogee, mean (+) and 95% ellipse, pad at triangle');
    save_fig(fig, 'c4_apogee_scatter_3d');
end

save('-v7', fullfile(here, '..', 'results', 'part_c_merged.mat'), 'C');

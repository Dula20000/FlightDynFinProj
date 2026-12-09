%PART_C_ANALYSIS Part (c): probability of and location for reaching 35 km.
%   Loads every chunk in results/mc_chunks (written by MC_CHUNK or
%   PART_C_MONTE_CARLO), merges them by case, and reports for each mass
%   layout and turbulence severity:
%     * P(reach 35 km) with a 95% Wilson confidence interval
%     * mean location of the 35 km crossing and its scatter (1-sigma and the
%       95% error ellipse), in km east/north of the pad and in lat/lon
%     * apogee statistics for flights that did not reach 35 km
%   Writes results/part_c_summary.csv and figures c1 to c3.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
cdir = fullfile(here, '..', 'results', 'mc_chunks');
files = dir(fullfile(cdir, '*.mat'));
if isempty(files), error('No Monte Carlo chunks found in %s', cdir); end

layouts = {'aft', 'nose'};
sevs = {'none', 'light', 'moderate', 'severe'};
col = [0.4 0.4 0.4; 0.30 0.60 0.90; 0.95 0.60 0.10; 0.80 0.15 0.15];
C = struct();
for f = 1:numel(files)
    D = load(fullfile(cdir, files(f).name));
    R = D.R; key = [R.layout '_' R.severity];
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

P0 = rocket_params();
csv = fullfile(here, '..', 'results', 'part_c_summary.csv');
fid = fopen(csv, 'w');
fprintf(fid, 'layout,severity,N,P_reach,CI95_low,CI95_high,tumbled_frac,mean_east_km,mean_north_km,std_east_km,std_north_km,mean_lat,mean_lon,mean_t35_s,median_apogee_km_if_not_reached\n');
fprintf('\n%-5s %-9s %5s %8s %17s %9s %20s %16s\n', 'mass', 'severity', 'N', 'P(35km)', '95% CI', 'tumbled', 'mean E, N [km]', '1-sig E, N [km]');
for i = 1:2
    for j = 1:4
        key = [layouts{i} '_' sevs{j}];
        if ~isfield(C, key), continue; end
        R = C.(key); n = R.N; k = sum(R.reached);
        [p, lo, hi] = wilson(k, n);
        ok = R.reached;
        mE = mean(R.east35(ok)); mN = mean(R.north35(ok));
        sE = std(R.east35(ok));  sN = std(R.north35(ok));
        mlat = mean(R.lat35(ok)); mlon = mean(R.lon35(ok));
        apo = median(R.h_end(~ok) - P0.launch.h)/1e3;
        fprintf('%-5s %-9s %5d %8.3f   [%5.3f, %5.3f] %9.3f   %7.2f, %7.2f   %6.2f, %6.2f\n', ...
                layouts{i}, sevs{j}, n, p, lo, hi, mean(R.tumbled), mE, mN, sE, sN);
        fprintf(fid, '%s,%s,%d,%.4f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.3f,%.5f,%.5f,%.2f,%.3f\n', ...
                layouts{i}, sevs{j}, n, p, lo, hi, mean(R.tumbled), mE, mN, sE, sN, ...
                mlat, mlon, mean(R.t35(ok)), apo);
    end
end
fclose(fid);
fprintf('Summary written to %s\n', csv);

%% Figure c1: 35 km crossing points (stable layout)
fig = figure('Position', [100 100 1000 450]);
subplot(1,2,1); hold on; leg = {};
for j = 1:4
    key = ['nose_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key); ok = R.reached;
    plot(R.east35(ok), R.north35(ok), '.', 'Color', col(j,:), 'MarkerSize', 8);
    leg{end+1} = sevs{j}; %#ok<SAGROW>
end
for j = 1:4
    key = ['nose_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key); ok = R.reached;
    if sum(ok) > 3, ellipse95(R.east35(ok), R.north35(ok), col(j,:)); end
end
plot(0, 0, 'k^', 'MarkerFaceColor', 'k');
axis equal; grid on; xlabel('east of pad [km]'); ylabel('north of pad [km]');
legend(leg, 'Location', 'best'); title('35 km crossing, masses from nose');
subplot(1,2,2); hold on;
for j = 1:4
    key = ['nose_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key); ok = R.reached;
    plot(R.lon35(ok), R.lat35(ok), '.', 'Color', col(j,:), 'MarkerSize', 8);
end
plot(P0.launch.lon, P0.launch.lat, 'k^', 'MarkerFaceColor', 'k');
grid on; xlabel('longitude [deg]'); ylabel('latitude [deg]'); title('Geodetic position');
save_fig(fig, 'c1_35km_footprint');

%% Figure c2: probability of reaching 35 km by case
fig = figure('Position', [100 100 700 380]); hold on;
xt = {};
x = 0;
for i = 1:2
    for j = 1:4
        key = [layouts{i} '_' sevs{j}];
        if ~isfield(C, key), continue; end
        R = C.(key); [p, lo, hi] = wilson(sum(R.reached), R.N);
        x = x + 1;
        bar(x, p, 'FaceColor', col(j,:));
        plot([x x], [lo hi], 'k', 'LineWidth', 1.5);
        xt{end+1} = sprintf('%s\n%s', layouts{i}, sevs{j}); %#ok<SAGROW>
    end
end
set(gca, 'XTick', 1:x, 'XTickLabel', xt); ylim([0 1.05]); grid on;
ylabel('P(reach 35 km)'); title('Probability of reaching 35 km (95% Wilson CI)');
save_fig(fig, 'c2_probability');

%% Figure c3: apogee/maximum altitude for the as-written layout, and max alpha
fig = figure('Position', [100 100 1000 380]);
subplot(1,2,1); hold on;
for j = 1:4
    key = ['aft_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key);
    hh = sort((R.h_end - P0.launch.h)/1e3);
    plot(hh, (1:numel(hh))/numel(hh), 'Color', col(j,:), 'LineWidth', 1.5);
end
grid on; xlabel('maximum altitude AGL [km]'); ylabel('CDF');
title('Masses from aft (as written): max altitude'); legend(sevs, 'Location', 'southeast');
subplot(1,2,2); hold on;
for j = 1:4
    key = ['nose_' sevs{j}];
    if ~isfield(C, key), continue; end
    R = C.(key); ok = R.reached;
    hh = sort(R.t35(ok));
    plot(hh, (1:numel(hh))/numel(hh), 'Color', col(j,:), 'LineWidth', 1.5);
end
grid on; xlabel('time to 35 km [s]'); ylabel('CDF');
title('Masses from nose: time to reach 35 km'); legend(sevs, 'Location', 'southeast');
save_fig(fig, 'c3_altitude_and_time');

save('-v7', fullfile(here, '..', 'results', 'part_c_merged.mat'), 'C');

% ------------------------------------------------------------------------
function [p, lo, hi] = wilson(k, n)
z = 1.959964;
p = k/n;
den = 1 + z^2/n;
mid = (p + z^2/(2*n))/den;
hw = z*sqrt(p*(1 - p)/n + z^2/(4*n^2))/den;
lo = max(mid - hw, 0); hi = min(mid + hw, 1);
end

function ellipse95(x, y, c)
mu = [mean(x); mean(y)];
S = cov(x, y);
[E, L] = eig(S);
th = linspace(0, 2*pi, 100);
k = sqrt(5.991);                       % chi-square 95%, 2 dof
pts = E*sqrt(max(L, 0))*k*[cos(th); sin(th)] + mu;
plot(pts(1,:), pts(2,:), '-', 'Color', c, 'LineWidth', 1.5);
end

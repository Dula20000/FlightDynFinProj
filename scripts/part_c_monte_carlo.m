%PART_C_MONTE_CARLO Part (c): run every Monte Carlo case, then analyse.
%   Each case is split into chunks of 50 flights saved in results/mc_chunks,
%   so a long run can be stopped and resumed (finished chunks are skipped).
%   Seeds are fixed, so the numbers are reproducible. With the Parallel
%   Computing Toolbox, change the for loop in RUN_MC to parfor.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src')); addpath(here);
cdir = fullfile(here, '..', 'results', 'mc_chunks');
if ~exist(cdir, 'dir'), mkdir(cdir); end

%        layout  severity    N
cases = {'aft',  'none',     100;
         'aft',  'light',    200;
         'aft',  'moderate', 200;
         'aft',  'severe',   200;
         'nose', 'none',     100;
         'nose', 'light',    300;
         'nose', 'moderate', 300;
         'nose', 'severe',   300};
base = struct('none', 1000, 'light', 2000, 'moderate', 3000, 'severe', 4000);
chunk = 50;

for c = 1:size(cases, 1)
    [lay, sev, N] = cases{c,:};
    b = base.(sev) + 100000*strcmp(lay, 'nose');
    for k = 0:N/chunk - 1
        out = fullfile(cdir, sprintf('%s_%s_%02d.mat', lay, sev, k));
        if exist(out, 'file'), continue; end
        fprintf('%s / %s, flights %d-%d ... ', lay, sev, k*chunk + 1, (k+1)*chunk); tic;
        mc_chunk(lay, sev, chunk, b + k*chunk, out);
        fprintf('%.0f s\n', toc);
    end
end

run(fullfile(here, 'part_c_analysis.m'));

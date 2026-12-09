%PART_C_MONTE_CARLO Part (c): run every Monte Carlo case, then analyse.
%   The 2-D east-west model is the course baseline. The 3-D model is run for
%   moderate and severe turbulence as an extension (lateral scatter plot).
%   Each case is split into chunks of 50 flights saved in results/mc_chunks,
%   so a long run can be stopped and resumed (finished chunks are skipped).
%   Seeds are fixed, so the numbers are reproducible. With the Parallel
%   Computing Toolbox, change the for loop in RUN_MC to parfor.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src')); addpath(here);
cdir = fullfile(here, '..', 'results', 'mc_chunks');
if ~exist(cdir, 'dir'), mkdir(cdir); end

%        model  severity    N
cases = {'2d',  'none',     100;
         '2d',  'light',    300;
         '2d',  'moderate', 300;
         '2d',  'severe',   300;
         '3d',  'moderate', 150;
         '3d',  'severe',   150};
base = struct('none', 1000, 'light', 2000, 'moderate', 3000, 'severe', 4000);
chunk = 50;

for c = 1:size(cases, 1)
    [mdl, sev, N] = cases{c,:};
    b = base.(sev) + 100000*strcmp(mdl, '3d');
    for k = 0:N/chunk - 1
        out = fullfile(cdir, sprintf('%s_%s_%02d.mat', mdl, sev, k));
        if exist(out, 'file'), continue; end
        fprintf('%s / %s, flights %d-%d ... ', mdl, sev, k*chunk + 1, (k+1)*chunk); tic;
        mc_chunk(mdl, sev, chunk, b + k*chunk, out);
        fprintf('%.0f s\n', toc);
    end
end

run(fullfile(here, 'part_c_analysis.m'));

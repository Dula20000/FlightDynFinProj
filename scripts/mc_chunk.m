function mc_chunk(model, severity, n, seed, outfile)
%MC_CHUNK Run one chunk of a Monte Carlo case and save it (for batch/cluster use).
%   mc_chunk('2d', 'moderate', 50, 3000, 'results/mc_chunks/x.mat')
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
R = run_mc(model, severity, n, seed);
save('-v7', outfile, 'R');
end

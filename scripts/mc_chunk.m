function mc_chunk(layout, severity, n, seed, outfile)
%MC_CHUNK Run one chunk of a Monte Carlo case and save it (for batch/cluster use).
%   mc_chunk('nose', 'moderate', 50, 3000, 'results/mc_chunks/x.mat')
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
R = run_mc(layout, severity, n, seed);
save('-v7', outfile, 'R');
end

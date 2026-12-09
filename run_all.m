%RUN_ALL Reproduce every result and figure of the TREL term project.
here = fileparts(mfilename('fullpath'));
run(fullfile(here, 'scripts', 'part_a_dryden.m'));
run(fullfile(here, 'scripts', 'run_nominal.m'));
run(fullfile(here, 'scripts', 'part_b_turbulence_levels.m'));
run(fullfile(here, 'scripts', 'part_c_monte_carlo.m'));

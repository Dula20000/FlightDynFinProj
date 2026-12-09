function R = run_mc(layout, severity, N, seed)
%RUN_MC Monte Carlo of the 35 km question for one mass layout and severity.
%   R = run_mc(layout, severity, N, seed)
%   layout   : 'aft' (mass table measured from the aft end, as in the brief)
%              or 'nose' (sensitivity case)
%   severity : 'none' | 'light' | 'moderate' | 'severe'
%   N        : number of flights
%   seed     : random seed (each flight i uses seed + i, so runs can be split
%              across machines and still be reproducible)
%   R is a struct of N x 1 arrays, one entry per flight. Replace the for
%   with parfor to use the Parallel Computing Toolbox.

P0 = rocket_params(layout);
P0.turb.severity = severity;

reached = false(N,1); t35 = nan(N,1); lat35 = nan(N,1); lon35 = nan(N,1);
east35 = nan(N,1); north35 = nan(N,1); V35 = nan(N,1); h_end = nan(N,1); h_max = nan(N,1);
max_alpha = nan(N,1); tumbled = false(N,1); SM0 = nan(N,1);
t_burn = nan(N,1); Isp = nan(N,1); elev = nan(N,1); az = nan(N,1);
m0 = nan(N,1); event = cell(N,1);

for i = 1:N
    rng(seed + i);
    P = sample_params(P0);
    r = simulate_flight(P, struct('log_every', 100));
    reached(i) = r.reached;  t35(i) = r.t35;  lat35(i) = r.lat35;
    lon35(i) = r.lon35;  east35(i) = r.east35;  north35(i) = r.north35;
    V35(i) = r.V35;  h_end(i) = r.h_end;  h_max(i) = r.h_max;  max_alpha(i) = r.max_alpha;
    tumbled(i) = r.tumbled;  SM0(i) = r.static_margin0;
    t_burn(i) = r.t_burn;  Isp(i) = r.Isp_sl;
    elev(i) = P.launch.elev;  az(i) = P.launch.az;
    m0(i) = sum(P.mass.m);  event{i} = r.event;
end

R = struct('layout', layout, 'severity', severity, 'N', N, 'seed', seed, ...
    'reached', reached, 't35', t35, 'lat35', lat35, 'lon35', lon35, ...
    'east35', east35, 'north35', north35, 'V35', V35, 'h_end', h_end, 'h_max', h_max, ...
    'max_alpha', max_alpha, 'tumbled', tumbled, 'SM0', SM0, ...
    't_burn', t_burn, 'Isp', Isp, 'elev', elev, 'az', az, 'm0', m0);
R.event = event;
end

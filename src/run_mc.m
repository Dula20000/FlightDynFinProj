function R = run_mc(model, severity, N, seed)
%RUN_MC Monte Carlo of apogee position for the 2-D or 3-D model.
%   R = run_mc(model, severity, N, seed)
%   model    : '2d' (east-west pitch plane, the course baseline) or '3d'
%   severity : 'none' | 'light' | 'moderate' | 'severe'
%   N        : number of flights
%   seed     : flight i uses rng(seed + i), so runs can be split across
%              machines and still be reproducible
%   R holds N x 1 arrays: apogee altitude above the pad, east and north
%   position at apogee [m], whether 35 km was reached, and diagnostics.
%   Replace the for with parfor to use the Parallel Computing Toolbox.

P0 = rocket_params();
P0.turb.severity = severity;

h_apo = nan(N,1); east_apo = nan(N,1); north_apo = zeros(N,1); t_apo = nan(N,1);
reached = false(N,1); t35 = nan(N,1); max_alpha = nan(N,1); tumbled = false(N,1);
SM0 = nan(N,1); m0 = nan(N,1); CDs = nan(N,1); tilt_e = nan(N,1); tilt_n = nan(N,1);
lat_apo = nan(N,1); lon_apo = nan(N,1); event = cell(N,1);

for i = 1:N
    rng(seed + i);
    P = sample_params(P0);
    if strcmpi(model, '2d')
        r = simulate_2d(P, struct('log_every', 1000));
    else
        r = simulate_flight(P, struct('log_every', 1000));
        north_apo(i) = r.north_apo; lat_apo(i) = r.lat_apo; lon_apo(i) = r.lon_apo;
    end
    h_apo(i) = r.h_apo;  east_apo(i) = r.east_apo;  t_apo(i) = r.t_apo;
    reached(i) = r.reached;  t35(i) = r.t35;  max_alpha(i) = r.max_alpha;
    tumbled(i) = r.tumbled;  SM0(i) = r.static_margin0;  m0(i) = sum(P.mass.m);
    CDs(i) = P.aero.CD_scale;  tilt_e(i) = P.launch.tilt_e;  tilt_n(i) = P.launch.tilt_n;
    event{i} = r.event;
end

R = struct('model', model, 'severity', severity, 'N', N, 'seed', seed, ...
    'h_apo', h_apo, 'east_apo', east_apo, 'north_apo', north_apo, 't_apo', t_apo, ...
    'lat_apo', lat_apo, 'lon_apo', lon_apo, 'reached', reached, 't35', t35, ...
    'max_alpha', max_alpha, 'tumbled', tumbled, 'SM0', SM0, 'm0', m0, ...
    'CD_scale', CDs, 'tilt_e', tilt_e, 'tilt_n', tilt_n);
R.event = event;
end

function res = simulate_flight(P, opts)
%SIMULATE_FLIGHT One 6-DOF flight of the TREL rocket on a rotating Earth.
%   res = simulate_flight(P) flies the vehicle defined by P (see
%   ROCKET_PARAMS, SAMPLE_PARAMS) from the launch rail until it reaches
%   P.sim.h_target, reaches apogee, hits the ground or exceeds t_max.
%   opts.log_every : keep every n-th step in the time history (default 10)
%   opts.gust_method : 'exact' (default) or 'euler'
%   opts.planar      : true removes the lateral inputs (v, p, r gusts and the
%                      north rail tilt), which reduces the model to the 2-D
%                      east-west pitch-plane case used to check SIMULATE_2D
%
%   Integration scheme per step h (Strang splitting):
%     1. Dryden gust states advanced with their exact O-U transition.
%     2. Half step of the exact exponential solution for the damping moments
%        (aerodynamic pitch/yaw/roll damping and jet damping), which are
%        stiff when the dynamic pressure is high.
%     3. Classical RK4 step for everything else.
%     4. Second half step of the damping solution.

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'log_every'), opts.log_every = 10; end
if ~isfield(opts, 'gust_method'), opts.gust_method = 'exact'; end
if ~isfield(opts, 'planar'), opts.planar = false; end

veh = build_vehicle(P);
wE  = 7.2921150e-5;
dt  = P.sim.dt;
b   = [P.turb.b_p, P.turb.b_qr];
L   = P.launch;
h0  = L.h;

%% Launch rail (1-D motion along a rail fixed to the rotating Earth)
r0e = lla2ecef(L.lat, L.lon, L.h);
Cne = ned2ecef_dcm(L.lat, L.lon);
tn = L.tilt_n; if opts.planar, tn = 0; end
u_ned = [tand(tn); tand(L.tilt_e); -1];  u_ned = u_ned/norm(u_ned);
u_e   = Cne * u_ned;
% body axes on the rail: x along the rail, y horizontal (south for a
% vertical rail, matching the 2-D convention), z = x cross y
y_ned = cross([0;1;0], u_ned);  y_ned = y_ned/norm(y_ned);
z_ned = cross(u_ned, y_ned);
Cbe   = Cne * [u_ned, y_ned, z_ned];
% effective gravity along the rail (gravity + centrifugal, Earth-fixed frame)
g_e   = gravity_j2(r0e) - cross([0;0;wE], cross([0;0;wE], r0e));
g_par = dot(g_e, u_e);
[~, pa0, rho0, a0] = atmos_us76(h0);

s = 0; sd = 0; t = 0;
while s < L.rail
    f = max(0, 1 - t/veh.eng.t_burn);
    m = mass_state(veh.M, f);
    T = veh.eng.T_sl + (veh.eng.pe - pa0)*veh.eng.Ae;
    D = aero_loads(veh, [sd; 0; 0], rho0, a0, 0, veh.eng.Ae);
    acc = (T + D(1))/m + g_par;
    acc = max(acc, 0);                 % held on the pad until T > weight
    sd = sd + acc*dt;  s = s + sd*dt;  t = t + dt;
end
t_rail = t; V_rail = sd;

th  = wE*t;
Cie = [cos(th) -sin(th) 0; sin(th) cos(th) 0; 0 0 1];
re  = r0e + s*u_e;
ve  = sd*u_e;
rI  = Cie*re;
vI  = Cie*(ve + cross([0;0;wE], re));
Cbi = Cie*Cbe;
q   = dcm2quat_bi(Cbi);
wb  = Cbi' * [0;0;wE];
x   = [rI; vI; q; wb];

%% Turbulence initial state
G.g = zeros(1,6); G.w_prev = 0; G.v_prev = 0;
turbOn = ~strcmpi(P.turb.severity, 'none');

%% Main loop
nmax = ceil((P.sim.t_max - t)/dt) + 1;
nlog = ceil(nmax/opts.log_every) + 2;
LOG = nan(nlog, 16);
il = 0; k = 0;
res.reached = false; res.event = 'tmax'; res.apogee = false;
[~, aux] = rocket_deriv(t, x, veh, G.g);
h_prev = aux.h; maxAlpha = 0; maxQ = 0; hMax = aux.h;
while t < P.sim.t_max
    % 1. gust update (body axes), AGL altitude, current airspeed
    if turbOn
        S = dryden_scales(max(aux.h - h0, 0), P.turb.severity);
        G = dryden_step(G, aux.V, S, b, dt, opts.gust_method);
        if opts.planar, G.g([2 4 6]) = 0; end
    end
    % 2-4. split integration
    x = damp_half(x, aux, G.g, veh, dt/2);
    k1 = rocket_deriv(t,        x,           veh, G.g);
    k2 = rocket_deriv(t + dt/2, x + dt/2*k1, veh, G.g);
    k3 = rocket_deriv(t + dt/2, x + dt/2*k2, veh, G.g);
    k4 = rocket_deriv(t + dt,   x + dt*k3,   veh, G.g);
    x  = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
    x(7:10) = x(7:10)/norm(x(7:10));
    t = t + dt;  k = k + 1;
    [~, aux] = rocket_deriv(t, x, veh, G.g);
    x = damp_half(x, aux, G.g, veh, dt/2);

    if aux.qbar > 1000, maxAlpha = max(maxAlpha, aux.alpha); end   % ignore near-apogee
    maxQ = max(maxQ, aux.qbar);
    hMax = max(hMax, aux.h);
    if mod(k, opts.log_every) == 0
        il = il + 1;
        LOG(il,:) = log_row(t, x, aux, G.g);
    end

    % events
    if aux.h >= P.sim.h_target && h_prev < P.sim.h_target && ~res.reached
        fr = (P.sim.h_target - h_prev)/(aux.h - h_prev);
        res.reached = true;
        res.t35  = t - dt*(1 - fr);
        res.lat35 = aux.lat; res.lon35 = aux.lon;
        res.V35 = aux.V;
        res.event = 'target';
        if P.sim.stop_at_target, break; end
    end
    vup = dot(x(4:6) - [-wE*x(2); wE*x(1); 0], x(1:3)/norm(x(1:3)));
    % apogee: only after burnout, since a tumbling vehicle can stop climbing
    % and then climb again while the engine is still running
    if t > max(t_rail + 1, veh.eng.t_burn) && vup < 0
        if ~res.reached, res.event = 'apogee'; end
        res.apogee = true;
        break
    end
    if aux.h < h0 - 50
        res.event = 'ground'; break
    end
    h_prev = aux.h;
end
il = il + 1; LOG(il,:) = log_row(t, x, aux, G.g);
LOG = LOG(1:il,:);

%% Outputs
res.t = LOG(:,1); res.h = LOG(:,2); res.lat = LOG(:,3); res.lon = LOG(:,4);
res.V = LOG(:,5); res.mach = LOG(:,6); res.alpha = LOG(:,7);
res.qbar = LOG(:,8); res.m = LOG(:,9); res.xcg = LOG(:,10); res.xcp = LOG(:,11);
res.gust = LOG(:,12:16);
res.h_end = aux.h; res.t_end = t; res.h_max = hMax;
res.t_rail = t_rail; res.V_rail = V_rail;
res.max_alpha = maxAlpha; res.max_qbar = maxQ;
res.t_burn = veh.eng.t_burn; res.Isp_sl = veh.eng.Isp_sl;
res.static_margin0 = (mass_xcg(veh, 1) - veh.x_cp0)/veh.d;   % calibres
res.tumbled = maxAlpha > deg2rad(90);
% local east/north offsets of the 35 km point from the pad [km]
if res.reached
    r35 = lla2ecef(res.lat35, res.lon35, h0);
    d = Cne' * (r35 - r0e);
    res.north35 = d(1)/1e3; res.east35 = d(2)/1e3;
else
    res.t35 = NaN; res.lat35 = NaN; res.lon35 = NaN; res.V35 = NaN;
    res.north35 = NaN; res.east35 = NaN;
end
% position at apogee (end of flight) relative to the pad [m]
d = Cne' * (lla2ecef(aux.lat, aux.lon, h0) - r0e);
res.t_apo = t; res.h_apo = aux.h - h0;
res.east_apo = d(2); res.north_apo = d(1);
res.lat_apo = aux.lat; res.lon_apo = aux.lon;
end

% ------------------------------------------------------------------------
function x = damp_half(x, aux, g, veh, h)
% Exact solution of I dw/dt = -C (w - w_g) - C_jet w over a sub-step h,
% with C held constant over the sub-step.
w  = x(11:13);
Cj = 0;
if veh.jet_damping, Cj = aux.mdot * aux.xcg^2; end   % nozzle exit at x = 0
Ct = [aux.Cp; aux.Cq + Cj; aux.Cq + Cj];
I  = [aux.Ixx; aux.Iyy; aux.Iyy];
Ca = [aux.Cp; aux.Cq; aux.Cq];
wg = g(4:6)';
weq = zeros(3,1);
nz = Ct > 0;
weq(nz) = Ca(nz) .* wg(nz) ./ Ct(nz);
x(11:13) = weq + (w - weq) .* exp(-Ct ./ I * h);
end

function row = log_row(t, x, aux, g)
row = [t, aux.h, aux.lat, aux.lon, aux.V, aux.mach, aux.alpha, aux.qbar, ...
       aux.m, aux.xcg, aux.xcp, g(1:5)];
end

function xcg = mass_xcg(veh, f)
[~, xcg] = mass_state(veh.M, f);
end

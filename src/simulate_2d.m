function res = simulate_2d(P, opts)
%SIMULATE_2D Longitudinal (pitch-plane) flight of the TREL rocket, east-up plane.
%   res = simulate_2d(P) flies the vehicle defined by P from the launch rail
%   to apogee in the vertical east-west plane through the launch site at
%   30.28 N, as the course update asks. The rotational pitch dynamics, the
%   Barrowman aerodynamics, the changing mass/CG/Iyy and the in-plane
%   Coriolis acceleration are all included.
%
%   States: x = [x_E; z; v_E; v_U; theta; q]
%     x_E, z  east and up position of the CG relative to the pad [m]
%     v_E,v_U velocity relative to the rotating Earth [m/s]
%     theta   pitch angle of the body axis above the east horizontal [rad]
%     q       pitch rate, positive when theta increases [rad/s]
%   Body axes: x_b = (cos th, sin th) forward, z_b = (sin th, -cos th), and
%   y_b = z_b x x_b points out of the plane, so q is the body y rate.
%
%   Rotating Earth: the local frame rotates at Omega = wE (cos(lat) N +
%   sin(lat) U). In the east-up plane the Coriolis acceleration -2 Omega x v
%   gives  a_E = -2 wE cos(lat) v_U  (vertical velocity pushes the rocket
%   west) and a_U = +2 wE cos(lat) v_E (Eotvos term, kept when P.sim.eotvos).
%   The north component (out of plane) is dropped. The centrifugal term is
%   absorbed in the local gravity, g(h) = g_lat (R/(R+h))^2.
%
%   Gusts: Dryden u_g (along x_b), w_g (along z_b) and q_g, with the rocket
%   length as the q_g length scale (course update).
%
%   Step (Strang splitting): exact gust transition, half step of the exact
%   pitch-damping solution, RK4 for the rest, second damping half step.
%
%   opts.log_every : keep every n-th step (default 10)

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'log_every'), opts.log_every = 10; end

veh = build_vehicle(P);
dt  = P.sim.dt;
L   = P.launch;
h0  = L.h;
c.wE   = 7.2921150e-5;
c.clat = cosd(L.lat);
c.Re   = 6371008.8;
s2 = sind(L.lat)^2;
c.g0 = 9.780327*(1 + 0.0053024*s2 - 0.0000058*sind(2*L.lat)^2);   % includes centrifugal
c.h0 = h0;
c.eot = P.sim.eotvos;
b = [P.turb.b_p, P.turb.b_qr];

%% Launch rail
th0 = deg2rad(90 - L.tilt_e);            % tilt toward east lowers theta
ub  = [cos(th0); sin(th0)];
[~, pa0, rho0, a0] = atmos_us76(h0);
s = 0; sd = 0; t = 0;
while s < L.rail
    f = max(0, 1 - t/veh.eng.t_burn);
    m = mass_state(veh.M, f);
    T = veh.eng.T_sl + (veh.eng.pe - pa0)*veh.eng.Ae;
    D = aero_loads(veh, [sd; 0; 0], rho0, a0, 0, veh.eng.Ae);
    acc = max((T + D(1))/m - c.g0*ub(2), 0);
    sd = sd + acc*dt;  s = s + sd*dt;  t = t + dt;
end
t_rail = t; V_rail = sd;
x = [s*ub; sd*ub; th0; 0];

%% Main loop
G.g = zeros(1,6); G.w_prev = 0; G.v_prev = 0;
turbOn = ~strcmpi(P.turb.severity, 'none');
nmax = ceil((P.sim.t_max - t)/dt) + 1;
LOG = nan(ceil(nmax/opts.log_every) + 2, 15);
il = 0; k = 0;
res.reached = false; res.event = 'tmax'; res.apogee = false;
res.t35 = NaN; res.x35 = NaN;
[~, aux] = deriv2d(t, x, veh, G.g, c);
h_prev = aux.h; maxAlpha = 0; maxQ = 0;
while t < P.sim.t_max
    if turbOn
        S = dryden_scales(max(aux.h, 0), P.turb.severity);
        G = dryden_step(G, aux.V, S, b, dt, 'exact');
    end
    x = damp_half2d(x, aux, G.g(5), veh, dt/2);
    k1 = deriv2d(t,        x,           veh, G.g, c);
    k2 = deriv2d(t + dt/2, x + dt/2*k1, veh, G.g, c);
    k3 = deriv2d(t + dt/2, x + dt/2*k2, veh, G.g, c);
    k4 = deriv2d(t + dt,   x + dt*k3,   veh, G.g, c);
    x  = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
    t = t + dt;  k = k + 1;
    [~, aux] = deriv2d(t, x, veh, G.g, c);
    x = damp_half2d(x, aux, G.g(5), veh, dt/2);

    if aux.qbar > 1000, maxAlpha = max(maxAlpha, aux.alpha); end   % ignore near-apogee
    maxQ = max(maxQ, aux.qbar);
    if mod(k, opts.log_every) == 0
        il = il + 1; LOG(il,:) = row2d(t, x, aux, G.g);
    end
    if ~res.reached && aux.h >= P.sim.h_target && h_prev < P.sim.h_target
        fr = (P.sim.h_target - h_prev)/(aux.h - h_prev);
        res.reached = true; res.t35 = t - dt*(1 - fr); res.x35 = x(1);
        if P.sim.stop_at_target, res.event = 'target'; break; end
    end
    if t > max(t_rail + 1, veh.eng.t_burn) && x(4) < 0
        res.event = 'apogee'; res.apogee = true; break
    end
    if aux.h < -50
        res.event = 'ground'; break
    end
    h_prev = aux.h;
end
il = il + 1; LOG(il,:) = row2d(t, x, aux, G.g);
LOG = LOG(1:il,:);

res.t = LOG(:,1); res.xE = LOG(:,2); res.h = LOG(:,3); res.V = LOG(:,4);
res.mach = LOG(:,5); res.alpha = LOG(:,6); res.theta = LOG(:,7); res.q = LOG(:,8);
res.qbar = LOG(:,9); res.m = LOG(:,10); res.xcg = LOG(:,11); res.xcp = LOG(:,12);
res.gust = LOG(:,13:15);
res.t_apo = t; res.h_apo = aux.h; res.east_apo = x(1);
res.t_rail = t_rail; res.V_rail = V_rail;
res.max_alpha = maxAlpha; res.max_qbar = maxQ;
res.t_burn = veh.eng.t_burn; res.Isp_sl = veh.eng.Isp_sl;
[~, xcg0] = mass_state(veh.M, 1);
res.static_margin0 = (xcg0 - veh.x_cp0)/veh.d;
res.tumbled = maxAlpha > pi/2;
end

% ------------------------------------------------------------------------
function [xd, aux] = deriv2d(t, x, veh, g, c)
th = x(5);
xb = [cos(th); sin(th)];  zb = [sin(th); -cos(th)];
h  = sqrt((c.Re + x(2))^2 + x(1)^2) - c.Re;     % height above the pad, curved Earth
[~, pa, rho, asnd] = atmos_us76(max(h + c.h0, 0));
f = max(0, 1 - t/veh.eng.t_burn);
[m, xcg, ~, Iyy] = mass_state(veh.M, f);
on = t < veh.eng.t_burn;

v   = x(3:4);
vair = v - (g(1)*xb + g(3)*zb);                   % gusts along body axes
vb  = [dot(vair, xb); 0; dot(vair, zb)];
[Fb, Mb, Cq, ~, info] = aero_loads(veh, vb, rho, asnd, xcg, on*veh.eng.Ae);
T = 0; mdot = 0;
if on
    T = veh.eng.T_sl + (veh.eng.pe - pa)*veh.eng.Ae;
    mdot = veh.eng.mdot;
end
F = (Fb(1) + T)*xb + Fb(3)*zb;
gl = c.g0 * (c.Re/(c.Re + h))^2;
acor = [-2*c.wE*c.clat*v(2); 2*c.wE*c.clat*v(1)*c.eot];
a = F/m + [0; -gl] + acor;
xd = [v; a; x(6); Mb(2)/Iyy];
if nargout > 1
    aux = struct('h', h, 'V', norm(vb), 'mach', info.mach, 'alpha', info.alpha, ...
        'qbar', info.qbar, 'm', m, 'xcg', xcg, 'xcp', info.xcp, 'Iyy', Iyy, ...
        'Cq', Cq, 'mdot', mdot);
end
end

function x = damp_half2d(x, aux, qg, veh, h)
% Exact solution of Iyy dq/dt = -Cq (q - q_g) - C_jet q over a sub-step h
% (the semi-exact pitch damping refinement from the tips deck).
Cj = 0;
if veh.jet_damping, Cj = aux.mdot * aux.xcg^2; end
Ct = aux.Cq + Cj;
if Ct <= 0, return; end
qeq = aux.Cq*qg/Ct;
x(6) = qeq + (x(6) - qeq)*exp(-Ct/aux.Iyy*h);
end

function r = row2d(t, x, aux, g)
r = [t, x(1), aux.h, aux.V, aux.mach, aux.alpha, x(5), x(6), aux.qbar, ...
     aux.m, aux.xcg, aux.xcp, g(1), g(3), g(5)];
end

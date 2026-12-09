function [xdot, aux] = rocket_deriv(t, x, veh, gust)
%ROCKET_DERIV 6-DOF rigid-body rates in an Earth-centred inertial frame.
%   State x = [r_I (3); v_I (3); q (4, scalar first, body->ECI); w_b (3)].
%   gust is the 1x6 Dryden vector [u v w p q r]_g in body axes. The ECI frame
%   coincides with WGS-84 ECEF at t = 0 and the atmosphere co-rotates with
%   the Earth. Aerodynamic damping moments are NOT included here; they are
%   applied by the exact exponential sub-step in SIMULATE_FLIGHT.

wE = 7.2921150e-5;
r = x(1:3); v = x(4:6); q = x(7:10); w = x(11:13);
q = q / norm(q);
Cbi = quat2dcm_bi(q);                  % body -> ECI

% Earth-fixed position, geodetic altitude, atmosphere
th  = wE * t;
Cie = [cos(th) -sin(th) 0; sin(th) cos(th) 0; 0 0 1];
re  = Cie' * r;
[lat, lon, h] = ecef2lla(re);
[~, pa, rho, asnd] = atmos_us76(max(h, 0));

% mass properties for the current propellant fraction
f = max(0, 1 - t / veh.eng.t_burn);
[m, xcg, Ixx, Iyy] = mass_state(veh.M, f);

% air-relative velocity in body axes (gust subtracted)
v_rel_I = v - [-wE*r(2); wE*r(1); 0];
vb = Cbi' * v_rel_I - gust(1:3)';
on = t < veh.eng.t_burn;
[Fa, Ma, Cq, Cp, info] = aero_loads(veh, vb, rho, asnd, xcg, on*veh.eng.Ae);

% thrust with ambient-pressure correction, along +x body through the CG
if on
    T = veh.eng.T_sl + (veh.eng.pe - pa) * veh.eng.Ae;
    mdot = veh.eng.mdot;
else
    T = 0; mdot = 0;
end
Fb = Fa + [T; 0; 0];

% translational dynamics
a_I = Cbi * Fb / m + gravity_j2(r);

% attitude kinematics and Euler's equations (axisymmetric inertia)
Om = [0 -w(1) -w(2) -w(3);
      w(1) 0 w(3) -w(2);
      w(2) -w(3) 0 w(1);
      w(3) w(2) -w(1) 0];
qdot = 0.5 * Om * q;
I = [Ixx; Iyy; Iyy];
wdot = (Ma - cross3(w, I .* w)) ./ I;

xdot = [v; a_I; qdot; wdot];

if nargout > 1
    aux.lat = lat; aux.lon = lon; aux.h = h; aux.re = re;
    aux.V = norm(vb); aux.mach = info.mach; aux.alpha = info.alpha;
    aux.qbar = info.qbar; aux.m = m; aux.xcg = xcg; aux.xcp = info.xcp;
    aux.Ixx = Ixx; aux.Iyy = Iyy; aux.Cq = Cq; aux.Cp = Cp;
    aux.mdot = mdot; aux.T = T; aux.rho = rho;
end
end

function V = build_vehicle(P)
%BUILD_VEHICLE Derived geometry, Barrowman aerodynamics, mass and engine data.
%   V = build_vehicle(P) turns a (possibly Monte Carlo sampled) parameter
%   struct from ROCKET_PARAMS / SAMPLE_PARAMS into the quantities used by
%   the equations of motion. All x locations in V are measured from the AFT
%   end (nozzle exit) and are positive forward.

g = P.geo;
V.L     = g.L_nose + g.L_body + g.L_aft;
V.d     = g.d;
V.A_ref = pi * g.d^2 / 4;

%% Barrowman: nose cone
switch lower(g.nose_shape)
    case 'cone',  kn = 2/3;
    otherwise,    kn = 0.466;            % tangent ogive
end
V.CNa_nose = 2;
V.x_nose   = V.L - kn * g.L_nose;        % CP location from aft

%% Barrowman: fins (trapezoidal, symmetric sweep as drawn)
R   = g.d/2;
s   = (g.span_tt - g.d)/2;               % exposed semi-span of one fin
cr  = g.c_root;  ct = g.c_tip;
xr  = (cr - ct)/2;                       % leading-edge sweep distance
lf  = sqrt(s^2 + (xr + ct/2 - cr/2)^2);  % mid-chord line length
N   = g.N_fin;
CNa_f = (1 + R/(s + R)) * (4*N*(s/g.d)^2) / (1 + sqrt(1 + (2*lf/(cr + ct))^2));
x_le_nose = g.L_nose + g.L_body - g.fin_le_off;   % fin root LE from nose tip
Xf_nose = x_le_nose + xr*(cr + 2*ct)/(3*(cr + ct)) ...
          + (cr + ct - cr*ct/(cr + ct))/6;
V.CNa_fin = CNa_f;
V.x_fin   = V.L - Xf_nose;
V.fin_s   = s;
V.fin_rm  = R + s/2;                     % mean radius for roll damping
V.fin_S   = 0.5*(cr + ct)*s;             % planform area of one fin
V.fin_AR  = 2*s^2 / V.fin_S;             % aspect ratio of a fin pair

% low-speed static CP (for reporting)
V.CNa0 = V.CNa_nose + V.CNa_fin;
V.x_cp0 = (V.CNa_nose*V.x_nose + V.CNa_fin*V.x_fin) / V.CNa0;

%% Body crossflow (large angle of attack, Jorgensen) for tumbling cases
V.A_plan = g.d*g.L_body + 0.5*g.d*g.L_nose*1.33;   % ogive ~ 2/3 of d*Ln
V.x_plan = (g.d*g.L_body*(g.L_aft + g.L_body/2) + ...
           0.5*g.d*g.L_nose*1.33*(V.L - 0.55*g.L_nose)) / V.A_plan;
V.Cdc    = 1.2;

%% Drag build-up (Barrowman 1967 / OpenRocket technical documentation)
% tangent-ogive wetted area by numerical integration of the profile
rho_o = (R^2 + g.L_nose^2) / (2*R);            % ogive radius
xs = linspace(0, g.L_nose, 200);
ys = sqrt(rho_o^2 - (g.L_nose - xs).^2) + R - rho_o;
dy = gradient(ys, xs);
V.S_wet_nose = trapz(xs, 2*pi*ys.*sqrt(1 + dy.^2));
V.S_wet_body = V.S_wet_nose + pi*g.d*g.L_body;
V.S_wet_fins = 2*N*0.5*(cr + ct)*s;            % both faces of every fin
V.fineness   = (g.L_nose + g.L_body) / g.d;
V.L_wet      = g.L_nose + g.L_body;            % length for the Reynolds number
V.t_fin      = g.t_fin;
V.c_fin      = 0.5*(cr + ct);
V.A_fin_front = N * g.t_fin * s;               % leading-edge and trailing-edge area
V.phi_nose   = atan(R / g.L_nose);             % equivalent cone half-angle
V.A_base     = V.A_ref;                        % body base, engine section ignored
V.rough      = P.aero.rough;
V.CD_scale = P.aero.CD_scale;
V.jet_damping = P.aero.jet_damping;

%% Mass
x = P.mass.x;
if strcmpi(P.mass.ref, 'nose'), x = V.L - x; end
M.x      = x;
M.m_prop = zeros(size(P.mass.m));
M.m_prop(P.mass.prop_idx) = P.mass.m(P.mass.prop_idx);
M.m_dry  = P.mass.m - M.m_prop;
M.r      = P.mass.r_gyr;
V.M = M;
V.m_prop0 = sum(M.m_prop);

%% Engine: isentropic nozzle, perfectly expanded at sea level (Canvas update)
pr = P.prop;
gam = pr.gamma;
Rg  = 8314.46 / pr.Mw;
Ae  = pi * g.d_exit^2 / 4;
At  = pi * g.d_throat^2 / 4;
eps = Ae / At;                            % 3.615
% exit Mach from the area ratio (supersonic root, bisection)
f  = @(Me) (1./Me) .* ((2/(gam+1)) * (1 + (gam-1)/2*Me.^2)).^((gam+1)/(2*(gam-1))) - eps;
lo = 1.0001; hi = 15;
for k = 1:80
    mid = 0.5*(lo + hi);
    if f(mid) > 0, hi = mid; else, lo = mid; end
end
Me = 0.5*(lo + hi);
Te = pr.Tt / (1 + (gam-1)/2*Me^2);
pt = pr.p_e * (1 + (gam-1)/2*Me^2)^(gam/(gam-1));   % chamber (total) pressure
V.eng.eps = eps;
V.eng.Me = Me;
V.eng.Ve = Me * sqrt(gam*Rg*Te);
V.eng.pe = pr.p_e;
V.eng.pt = pt;
V.eng.Ae = Ae;
V.eng.At = At;
% choked mass flow through the throat
V.eng.mdot = At*pt/sqrt(pr.Tt) * sqrt(gam/Rg) * ((gam+1)/2)^(-(gam+1)/(2*(gam-1)));
V.eng.T_sl = V.eng.mdot * V.eng.Ve;       % = 15.5 kN, since p_e = p_a(0)
V.eng.T_sl_spec = pr.T_sl;
V.eng.t_burn = V.m_prop0 / V.eng.mdot;
V.eng.Isp_sl = V.eng.Ve / 9.80665;
V.eng.Isp_vac = (V.eng.T_sl + pr.p_e*Ae) / V.eng.mdot / 9.80665;
end

function [F, M, Cq, Cp, info] = aero_loads(veh, vb, rho, a_snd, xcg, Ae_on)
%AERO_LOADS Static aerodynamic force and moment in body axes (Barrowman).
%   [F, M, Cq, Cp] = aero_loads(veh, vb, rho, a_snd, xcg)
%   vb    : 3x1 velocity of the vehicle relative to the air, body axes [m/s]
%           (gust velocity already subtracted)
%   xcg   : CG location from the aft end [m]
%   Ae_on : nozzle exit area while the engine runs (reduces base drag), 0 if off
%   F, M  : 3x1 force [N] and moment about the CG [N m], body axes
%   Cq    : pitch/yaw aerodynamic damping constant [N m s], M = -Cq*(omega-omega_g)
%   Cp    : roll damping constant [N m s]
%   Body axes: x forward along the centreline, y right, z down.

if nargin < 6, Ae_on = 0; end
V = norm(vb);
F = zeros(3,1); M = zeros(3,1); Cq = 0; Cp = 0;
info = struct('alpha', 0, 'mach', 0, 'qbar', 0, 'xcp', veh.x_cp0, 'CNa', veh.CNa0, 'CD', 0);
if V < 1e-3, return; end

qbar = 0.5 * rho * V^2;
A    = veh.A_ref;
mach = V / a_snd;
K    = fin_mach_factor(mach, veh.fin_AR);

vperp = [0; vb(2); vb(3)];
sp = norm(vperp);
sa = sp / V;                         % sin(total angle of attack)
if sp > 1e-9, nhat = vperp / sp; else, nhat = [0; 0; 0]; end

% normal force contributions, each acting at its own CP
CN_nose = veh.CNa_nose * sa;
CN_fin  = K * veh.CNa_fin * sa;
CN_body = veh.Cdc * (veh.A_plan / A) * sa^2;
Fn_nose = -qbar * A * CN_nose * nhat;
Fn_fin  = -qbar * A * CN_fin  * nhat;
Fn_body = -qbar * A * CN_body * nhat;

% axial (drag) force along -x
CD = veh.CD_scale * cd_buildup(veh, mach, V, rho, a_snd, Ae_on);
info.CD = CD;
Fa = [-qbar * A * CD * (vb(1)/V); 0; 0];

F = Fa + Fn_nose + Fn_fin + Fn_body;
% r x F with r = [l; 0; 0] gives [0; -l*F_z; l*F_y]
Fl = (veh.x_nose - xcg)*Fn_nose + (veh.x_fin - xcg)*Fn_fin + (veh.x_plan - xcg)*Fn_body;
M = [0; -Fl(3); Fl(2)];

% Barrowman/OpenRocket damping: sum of CNa_i * A * (arm_i)^2, times rho V / 2
Cq = 0.5 * rho * V * A * (veh.CNa_nose*(veh.x_nose - xcg)^2 + ...
                          K*veh.CNa_fin*(veh.x_fin - xcg)^2);
Cp = rho * V * A * K * veh.CNa_fin * veh.fin_rm^2;

CNa = veh.CNa_nose + K*veh.CNa_fin;
info.alpha = atan2(sp, vb(1));       % 0 to 180 deg, so tumbling shows
info.mach  = mach;
info.qbar  = qbar;
info.CNa   = CNa;
info.xcp   = (veh.CNa_nose*veh.x_nose + K*veh.CNa_fin*veh.x_fin) / CNa;
end

% ------------------------------------------------------------------------
function K = fin_mach_factor(M, AR)
% Compressibility factor on the Barrowman fin normal-force slope.
% Subsonic: lifting-line slope 2*pi*AR/(2 + sqrt(4 + (AR*beta)^2)), which is
% the Barrowman fin term with beta = sqrt(1 - M^2) restored. At M = 1 it
% reaches the slender-wing limit (pi/2)*AR. Supersonic: Ackeret 4/beta,
% capped at the slender-wing limit, which governs these low aspect-ratio
% fins (AR ~ 0.5) until about Mach 5. K is the ratio to the M = 0 value.
c0 = 2*pi*AR / (2 + sqrt(4 + AR^2));
cs = pi/2*AR;
if M < 1
    beta = sqrt(1 - M^2);
    c = 2*pi*AR / (2 + sqrt(4 + (AR*beta)^2));
else
    beta = sqrt(max(M^2 - 1, 1e-6));
    c = min(4/beta, cs);
end
K = c / c0;
end

function CD = cd_buildup(veh, M, V, rho, a_snd, Ae_on)
% Zero-lift drag coefficient (reference area A_ref) from the component
% build-up of Barrowman (1967) as implemented in the OpenRocket technical
% documentation (Niskanen, 2013, section 3.4): skin friction with
% compressibility and roughness limits, nose pressure drag, fin leading-edge
% and trailing-edge pressure drag, and base drag (reduced by the nozzle exit
% area while the engine runs).
A = veh.A_ref;
% --- skin friction
T  = a_snd^2 / (1.4*287.0528);
mu = 1.458e-6 * T^1.5 / (T + 110.4);          % Sutherland
Re = rho*V*veh.L_wet / mu;
if Re < 1e4
    Cf = 1.48e-2;
else
    Cf = 1/(1.50*log(Re) - 5.6)^2;
end
Cfr = 0.032*(veh.rough/veh.L_wet)^0.2;        % roughness-limited value
if M < 1
    Cf = Cf*(1 - 0.1*M^2);  Cfr = Cfr*(1 - 0.1*M^2);
else
    Cf = Cf/(1 + 0.15*M^2)^0.58;  Cfr = Cfr/(1 + 0.18*M^2);
end
Cf = max(Cf, Cfr);
CDf = Cf*((1 + 1/(2*veh.fineness))*veh.S_wet_body + ...
          (1 + 2*veh.t_fin/veh.c_fin)*veh.S_wet_fins) / A;
% --- nose pressure drag (equivalent cone, zero below M = 0.8)
phi = rad2deg(veh.phi_nose);
cdn_sup = @(m) (0.083 + 0.096/m^2)*(phi/10)^1.69;
if M <= 0.8
    CDn = 0;
elseif M < 1.3
    CDn = cdn_sup(1.3)*(M - 0.8)/0.5;
else
    CDn = cdn_sup(M);
end
% --- fin leading edge (rounded) and trailing edge (square) pressure drag
if M < 0.9
    cle = (1 - M^2)^(-0.417) - 1;
else
    cle = 1.214 - 0.502/M^2 + 0.1095/M^4;
end
cb = base_cd(M);
CDfin = (cle + cb)*veh.A_fin_front / A;
% --- base drag
CDb = cb*max(veh.A_base - Ae_on, 0) / A;
CD = CDf + CDn + CDfin + CDb;
end

function cb = base_cd(M)
if M < 1
    cb = 0.12 + 0.13*M^2;
else
    cb = 0.25/M;
end
end

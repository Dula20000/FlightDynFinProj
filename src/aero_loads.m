function [F, M, Cq, Cp, info] = aero_loads(veh, vb, rho, a_snd, xcg)
%AERO_LOADS Static aerodynamic force and moment in body axes (Barrowman).
%   [F, M, Cq, Cp] = aero_loads(veh, vb, rho, a_snd, xcg)
%   vb    : 3x1 velocity of the vehicle relative to the air, body axes [m/s]
%           (gust velocity already subtracted)
%   xcg   : CG location from the aft end [m]
%   F, M  : 3x1 force [N] and moment about the CG [N m], body axes
%   Cq    : pitch/yaw aerodynamic damping constant [N m s], M = -Cq*(omega-omega_g)
%   Cp    : roll damping constant [N m s]
%   Body axes: x forward along the centreline, y right, z down.

V = norm(vb);
F = zeros(3,1); M = zeros(3,1); Cq = 0; Cp = 0;
info = struct('alpha', 0, 'mach', 0, 'qbar', 0, 'xcp', veh.x_cp0, 'CNa', veh.CNa0);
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
CD = veh.CD_scale * cd0_table(mach);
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

function CD = cd0_table(M)
% Zero-lift drag of a slender finned sounding rocket (power-off, typical).
Mt  = [0    0.6  0.9  1.05 1.2  1.5  2.0  3.0  5.0  10];
CDt = [0.40 0.40 0.50 0.75 0.70 0.60 0.50 0.40 0.32 0.30];
CD = lerp1(Mt, CDt, M);
end

function G = dryden_step(G, V, S, b, h, method, n)
%DRYDEN_STEP Advance the six Dryden gust states by one time step h.
%   G = dryden_step(G, V, S, b, h, method) updates the gust struct G with
%       g      = [u_g v_g w_g p_g q_g r_g]  (m/s and rad/s, body axes)
%       zw, zv = internal filter states of the q_g and r_g filters (exact)
%       w_prev, v_prev = previous-step w_g, v_g (Euler form)
%   using airspeed V [m/s], scales S from DRYDEN_SCALES, reference lengths
%   b = [b_p, b_qr] [m] and step h [s]. Per the course update, b_p is the fin
%   span and b_qr is the rocket length. A scalar b is used for all three.
%   n (optional) is a 6x1 standard normal vector.
%
%   Continuous model (MIL-F-8785C, as given in the course):
%       du_g = -a_u u_g dt + sig_u sqrt(2 a_u) dW,     a_u = V/L_u  (same for v, w)
%       dp_g = -a_p p_g dt + sig_p sqrt(2 a_p) dW,     a_p = pi V/(4b),
%              sig_p = 0.954 sig_w / (L_w b^2)^(1/3)
%       q_g  = -(pi/4b) s/(s + c_q) w_g,               c_q = pi V/(4b)
%       r_g  = +(pi/3b) s/(s + c_r) v_g,               c_r = pi V/(3b)
%
%   method = 'exact' (default): exact transition and covariance of the
%   linear SDE over the step, holding V constant. The q_g and r_g filters are
%   written as q_g = -(pi/4b)(w_g - c_q z_w) with dz_w/dt = w_g - c_q z_w, and
%   (w_g, z_w) is propagated jointly, so the stationary variances are right
%   for any step size and the scheme cannot go unstable as V grows.
%
%   method = 'euler': the Euler-Maruyama difference equations from the
%   course slides,
%       x(t+h) = (1 - a h) x(t) + sig sqrt(2 a h) N(0,1)
%       q_g(t+h) = (1 - c_q h) q_g(t) - pi/(4b) [w_g(t) - w_g(t-h)]
%       r_g(t+h) = (1 - c_r h) r_g(t) + pi/(3b) [v_g(t) - v_g(t-h)]
%   which are only stable for a h < 2 and c h < 2.

if nargin < 6 || isempty(method), method = 'exact'; end
if nargin < 7 || isempty(n), n = randn(6,1); end
if ~isfield(G, 'zw'), G.zw = 0; G.zv = 0; end
V = max(V, 1e-3);

g  = G.g;
au = V/S.L_u; av = V/S.L_v; aw = V/S.L_w;
if numel(b) == 2, bp = b(1); bq = b(2); else, bp = b; bq = b; end
ap = pi*V/(4*bp); sp = 0.954*S.sig_w/(S.L_w*bp^2)^(1/3);
cq = pi*V/(4*bq); kq = pi/(4*bq);
cr = pi*V/(3*bq); kr = pi/(3*bq);

if strcmpi(method, 'exact')
    u = ou_exact(g(1), au, S.sig_u, h, n(1));
    p = ou_exact(g(4), ap, sp,      h, n(4));
    [w, zw] = ou_filter_exact(g(3), G.zw, aw, S.sig_w, cq, h, n([3 5]));
    [v, zv] = ou_filter_exact(g(2), G.zv, av, S.sig_v, cr, h, n([2 6]));
    q = -kq*(w - cq*zw);
    r =  kr*(v - cr*zv);
    G.zw = zw; G.zv = zv;
else
    u = (1 - au*h)*g(1) + S.sig_u*sqrt(2*au*h)*n(1);
    v = (1 - av*h)*g(2) + S.sig_v*sqrt(2*av*h)*n(2);
    w = (1 - aw*h)*g(3) + S.sig_w*sqrt(2*aw*h)*n(3);
    p = (1 - ap*h)*g(4) + sp*sqrt(2*ap*h)*n(4);
    q = (1 - cq*h)*g(5) - kq*(g(3) - G.w_prev);
    r = (1 - cr*h)*g(6) + kr*(g(2) - G.v_prev);
end
G.w_prev = g(3);
G.v_prev = g(2);
G.g = [u v w p q r];
end

% ------------------------------------------------------------------------
function x = ou_exact(x, a, sig, h, n)
% x(t+h) = e^{-a h} x(t) + sig sqrt(1 - e^{-2 a h}) N(0,1)
x = exp(-a*h)*x + sig*sqrt(-expm1(-2*a*h))*n;
end

function [w, z] = ou_filter_exact(w, z, a, sig, c, h, n)
% Exact step of  dw = -a w dt + sig sqrt(2a) dW,  dz = (w - c z) dt.
ea = exp(-a*h); ec = exp(-c*h);
if abs(c - a) < 1e-6*max(c, a)
    c = a*(1 + 1e-6);                  % avoid the removable singularity
    ec = exp(-c*h);
end
d   = c - a;
Ia  = -expm1(-2*a*h)/(2*a);
Iac = -expm1(-(a + c)*h)/(a + c);
Ic  = -expm1(-2*c*h)/(2*c);
qn  = 2*a*sig^2;                        % white-noise intensity
Q11 = qn*Ia;
Q12 = qn*(Ia - Iac)/d;
Q22 = qn*(Ia - 2*Iac + Ic)/d^2;
% mean propagation
z = ec*z + (ea - ec)/d*w;
w = ea*w;
% correlated noise via a 2x2 Cholesky factor
l11 = sqrt(max(Q11, 0));
if l11 > 0
    l21 = Q12/l11;
    l22 = sqrt(max(Q22 - l21^2, 0));
else
    l21 = 0; l22 = sqrt(max(Q22, 0));
end
w = w + l11*n(1);
z = z + l21*n(1) + l22*n(2);
end

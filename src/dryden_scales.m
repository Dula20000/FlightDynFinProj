function S = dryden_scales(h, severity)
%DRYDEN_SCALES Turbulence intensities and length scales, MIL-F-8785C / MIL-HDBK-1797.
%   S = dryden_scales(h, severity) for altitude h [m] above ground level and
%   severity 'none' | 'light' | 'moderate' | 'severe' (or a numeric
%   probability of exceedance, e.g. 1e-3). Returns a struct with fields
%   sig_u, sig_v, sig_w [m/s] and L_u, L_v, L_w [m].
%
%   Low altitude (h <= 1000 ft):
%       L_w = h,  L_u = L_v = h / (0.177 + 0.000823 h)^1.2
%       sig_w = 0.1 W20,  sig_u = sig_v = sig_w / (0.177 + 0.000823 h)^0.4
%   Medium/high altitude (h >= 2000 ft):
%       L_u = L_v = L_w = 1750 ft,  sig_u = sig_v = sig_w = sig(h, P_exceed)
%       with sig(h, P) from the MIL-HDBK-1797 probability of exceedance chart.
%   1000 ft < h < 2000 ft: linear interpolation between the two limits.
%   Above 80,000 ft the chart is tapered linearly to zero at 100,000 ft.

ft = 0.3048;
hf = max(h / ft, 10);                 % altitude in feet, clamped at 10 ft

[W20, Pex] = severity_levels(severity);

S = struct('sig_u', 0, 'sig_v', 0, 'sig_w', 0, ...
           'L_u', 1750*ft, 'L_v', 1750*ft, 'L_w', 1750*ft);
if W20 == 0 && Pex == 0
    return                             % no turbulence: sigmas stay zero
end

if hf <= 1000
    [Lu, Lv, Lw] = low_L(hf);
    [su, sv, sw] = low_sig(hf, W20);
elseif hf >= 2000
    Lu = 1750; Lv = 1750; Lw = 1750;
    s = high_sig(hf, Pex); su = s; sv = s; sw = s;
else
    f = (hf - 1000) / 1000;
    [Lu1, Lv1, Lw1] = low_L(1000);
    [su1, sv1, sw1] = low_sig(1000, W20);
    s2 = high_sig(2000, Pex);
    Lu = Lu1 + f*(1750 - Lu1); Lv = Lv1 + f*(1750 - Lv1); Lw = Lw1 + f*(1750 - Lw1);
    su = su1 + f*(s2 - su1);  sv = sv1 + f*(s2 - sv1);  sw = sw1 + f*(s2 - sw1);
end

% convert from ft and ft/s to SI
S.L_u = Lu*ft; S.L_v = Lv*ft; S.L_w = Lw*ft;
S.sig_u = su*ft; S.sig_v = sv*ft; S.sig_w = sw*ft;
end

% ------------------------------------------------------------------------
function [Lu, Lv, Lw] = low_L(hf)
Lw = hf;
Lu = hf / (0.177 + 0.000823*hf)^1.2;
Lv = Lu;
end

function [su, sv, sw] = low_sig(hf, W20)
sw = 0.1 * W20;                        % W20 in ft/s
su = sw / (0.177 + 0.000823*hf)^0.4;
sv = su;
end

function s = high_sig(hf, Pex)
% MIL-HDBK-1797 RMS turbulence amplitude [ft/s] vs altitude [ft]
alt = [500 1750 3750 7500 15000 25000 35000 45000 55000 65000 75000 80000 100000];
P   = [2e-1 1e-1 1e-2 1e-3 1e-4 1e-5 1e-6];
tab = [ 3.2  2.2  1.5  0    0    0    0    0    0    0    0    0   0;
        4.2  3.6  3.3  1.6  0    0    0    0    0    0    0    0   0;
        6.6  6.9  7.4  6.7  4.6  2.7  0.4  0    0    0    0    0   0;
        8.6  9.6 10.6 10.1  8.0  6.6  5.0  4.2  2.7  0    0    0   0;
       11.8 13.0 16.0 15.1 11.6  9.7  8.1  8.2  7.9  4.9  3.2  2.1 0;
       15.6 17.6 23.0 23.6 22.1 20.0 16.0 15.1 12.1  7.9  6.2  5.1 0;
       18.7 21.5 28.4 30.2 30.7 31.0 25.2 23.1 17.5 10.7  8.4  7.2 0];
hf = min(max(hf, alt(1)), alt(end));
% interpolate in log10(P) between rows, then linearly in altitude
lp = log10(P);
col = zeros(numel(P), 1);
for i = 1:numel(P)
    col(i) = lerp1(alt, tab(i,:), hf);
end
x = log10(Pex);
x = min(max(x, lp(end)), lp(1));
s = lerp1(fliplr(lp), flipud(col)', x);
end

function [W20, Pex] = severity_levels(sev)
kt = 1.68781;                          % ft/s per knot
if isnumeric(sev)
    Pex = sev;
    % map exceedance probability to a low-altitude wind via the same classes
    W20 = lerp1([-5 -3 -2], [45 30 15], log10(sev)) * kt;
    return
end
switch lower(sev)
    case 'none',     W20 = 0;     Pex = 0;
    case 'light',    W20 = 15*kt; Pex = 1e-2;
    case 'moderate', W20 = 30*kt; Pex = 1e-3;
    case 'severe',   W20 = 45*kt; Pex = 1e-5;
    otherwise, error('dryden_scales:severity', 'Unknown severity "%s".', sev);
end
end

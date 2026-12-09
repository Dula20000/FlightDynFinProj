function [T, p, rho, a] = atmos_us76(h)
%ATMOS_US76 U.S. Standard Atmosphere 1976, 0 to 86 km geometric altitude.
%   [T, p, rho, a] = atmos_us76(h) with h the geometric altitude in metres
%   (scalar or array). Returns temperature [K], pressure [Pa], density
%   [kg/m^3] and speed of sound [m/s]. Values below 0 m use the sea-level
%   lapse rate; values above 86 km are clamped to the 86 km layer.

R0  = 6356766;          % effective Earth radius for geopotential [m]
g0  = 9.80665;
Rs  = 287.0528;         % specific gas constant of air [J/(kg K)]
gam = 1.4;

Hb = [0 11000 20000 32000 47000 51000 71000 84852];      % geopotential base [m]
Lb = [-6.5 0 1.0 2.8 0 -2.8 -2.0 0] * 1e-3;              % lapse rate [K/m]
Tb = [288.15 216.65 216.65 228.65 270.65 270.65 214.65 186.946];
Pb = [101325 22632.06 5474.889 868.0187 110.9063 66.93887 3.956420 0.3733836];

h  = min(h, 86000);
H  = R0 .* h ./ (R0 + h);              % geopotential altitude
T  = zeros(size(h)); p = T;
for k = 1:numel(H)
    i = find(H(k) >= Hb, 1, 'last');
    if isempty(i), i = 1; end
    dH = H(k) - Hb(i);
    T(k) = Tb(i) + Lb(i) * dH;
    if Lb(i) == 0
        p(k) = Pb(i) * exp(-g0 * dH / (Rs * Tb(i)));
    else
        p(k) = Pb(i) * (Tb(i) / T(k))^(g0 / (Rs * Lb(i)));
    end
end
rho = p ./ (Rs .* T);
a   = sqrt(gam * Rs .* T);
end

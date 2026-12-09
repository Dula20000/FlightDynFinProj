function [lat, lon, h] = ecef2lla(r)
%ECEF2LLA WGS-84 ECEF [m] to geodetic latitude/longitude [deg] and height [m].
%   Bowring's closed-form method (sub-millimetre for near-Earth points).
a = 6378137.0; f = 1/298.257223563;
b = a*(1 - f); e2 = f*(2 - f); ep2 = e2/(1 - e2);
x = r(1); y = r(2); z = r(3);
p = hypot(x, y);
th = atan2(z*a, p*b);
la = atan2(z + ep2*b*sin(th)^3, p - e2*a*cos(th)^3);
lo = atan2(y, x);
N  = a / sqrt(1 - e2*sin(la)^2);
h  = p/cos(la) - N;
lat = rad2deg(la); lon = rad2deg(lo);
end

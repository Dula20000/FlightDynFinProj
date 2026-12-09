function r = lla2ecef(lat, lon, h)
%LLA2ECEF Geodetic latitude/longitude [deg] and height [m] to WGS-84 ECEF [m].
a = 6378137.0; e2 = 6.69437999014e-3;
la = deg2rad(lat); lo = deg2rad(lon);
N = a / sqrt(1 - e2*sin(la)^2);
r = [(N + h)*cos(la)*cos(lo);
     (N + h)*cos(la)*sin(lo);
     (N*(1 - e2) + h)*sin(la)];
end

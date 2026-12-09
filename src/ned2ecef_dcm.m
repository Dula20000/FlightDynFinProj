function C = ned2ecef_dcm(lat, lon)
%NED2ECEF_DCM Rotation matrix taking local North-East-Down vectors to ECEF.
la = deg2rad(lat); lo = deg2rad(lon);
C = [-sin(la)*cos(lo), -sin(lo), -cos(la)*cos(lo);
     -sin(la)*sin(lo),  cos(lo), -cos(la)*sin(lo);
      cos(la),          0,       -sin(la)];
end

function q = dcm2quat_bi(C)
%DCM2QUAT_BI Scalar-first quaternion from a body-to-inertial rotation matrix.
tr = trace(C);
if tr > 0
    s = 2*sqrt(tr + 1);
    q = [s/4; (C(3,2)-C(2,3))/s; (C(1,3)-C(3,1))/s; (C(2,1)-C(1,2))/s];
elseif C(1,1) > C(2,2) && C(1,1) > C(3,3)
    s = 2*sqrt(1 + C(1,1) - C(2,2) - C(3,3));
    q = [(C(3,2)-C(2,3))/s; s/4; (C(1,2)+C(2,1))/s; (C(1,3)+C(3,1))/s];
elseif C(2,2) > C(3,3)
    s = 2*sqrt(1 + C(2,2) - C(1,1) - C(3,3));
    q = [(C(1,3)-C(3,1))/s; (C(1,2)+C(2,1))/s; s/4; (C(2,3)+C(3,2))/s];
else
    s = 2*sqrt(1 + C(3,3) - C(1,1) - C(2,2));
    q = [(C(2,1)-C(1,2))/s; (C(1,3)+C(3,1))/s; (C(2,3)+C(3,2))/s; s/4];
end
q = q / norm(q);
end

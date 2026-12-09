function g = gravity_j2(r)
%GRAVITY_J2 Gravitational acceleration with the J2 term, Earth-centred frame [m/s^2].
mu = 3.986004418e14; Re = 6378137.0; J2 = 1.08262668e-3;
rn = norm(r); z2 = (r(3)/rn)^2; k = 1.5*J2*(Re/rn)^2;
g = -mu/rn^3 * [r(1)*(1 + k*(1 - 5*z2));
                r(2)*(1 + k*(1 - 5*z2));
                r(3)*(1 + k*(3 - 5*z2))];
end

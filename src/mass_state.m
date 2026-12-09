function [m, xcg, Ixx, Iyy] = mass_state(M, f)
%MASS_STATE Mass, CG and inertia for a propellant fraction f in [0, 1].
%   M is the struct produced by BUILD_VEHICLE (fields x, m_dry, m_prop, r).
%   xcg is measured from the aft end [m]. Inertias are about the CG [kg m^2].
%   Iyy treats every mass as a point mass, as the course asks. Ixx (3-D only)
%   treats each mass as a thin disk of radius M.r.

mi  = M.m_dry + f * M.m_prop;
m   = sum(mi);
xcg = sum(mi .* M.x) / m;
Ixx = sum(mi) * M.r^2 / 2;
Iyy = sum(mi .* (M.x - xcg).^2);          % point masses (Canvas update)
end

function P = sample_params(P0)
%SAMPLE_PARAMS Draw one Monte Carlo realisation of the rocket parameters.
%   Tolerances from the brief are uniform: every dimension +-2 mm, every
%   mass location +-2 mm and every lumped mass +-0.1 kg. Parameters the
%   brief does not fix (drag accuracy, rail pointing) get reasonable ranges,
%   as the tips deck allows (slide 12).

P = P0;
U = @(a, b) a + (b - a)*rand();
tol = P0.geo.tol;

% geometry (+-2 mm on each dimension in Figure 1). The nozzle diameters are
% the instructor's back-solved values and are held fixed so that the mass
% flow stays at its exact value.
fld = {'L_nose','L_body','L_aft','d','c_root','c_tip','span_tt','fin_le_off'};
for i = 1:numel(fld)
    P.geo.(fld{i}) = P0.geo.(fld{i}) + U(-tol, tol);
end
P.turb.b_p  = P.geo.span_tt;
P.turb.b_qr = P.geo.L_nose + P.geo.L_body + P.geo.L_aft;

% mass table (+-2 mm location, +-0.1 kg mass)
n = numel(P0.mass.m);
P.mass.x = P0.mass.x + P0.mass.tol_x*(2*rand(1,n) - 1);
P.mass.m = max(P0.mass.m + P0.mass.tol_m*(2*rand(1,n) - 1), 0);
P.mass.m(P0.mass.m == 0) = 0;          % the empty station stays empty
P.mass.x(1) = max(P.mass.x(1), 0);

% drag model uncertainty (build-up method accuracy, roughly +-10%)
P.aero.CD_scale = U(0.9, 1.1);

% launch rail pointing: +-0.5 deg tilt from vertical
P.launch.tilt_e = U(-0.5, 0.5);
P.launch.tilt_n = U(-0.5, 0.5);        % used by the 3-D model only
end

function P = sample_params(P0)
%SAMPLE_PARAMS Draw one Monte Carlo realisation of the rocket parameters.
%   Tolerances from the brief are uniform: every dimension +-2 mm, every
%   mass location +-2 mm and every lumped mass +-0.1 kg. Parameters the
%   brief does not fix are given ranges that are reasonable for a
%   LOX/ethanol vehicle of the TREL type (tips deck, slide 12).

P = P0;
U = @(a, b) a + (b - a)*rand();
tol = P0.geo.tol;

% geometry (+-2 mm on each dimension in Figure 1)
fld = {'L_nose','L_body','L_aft','d','d_exit','c_root','c_tip','span_tt','fin_le_off'};
for i = 1:numel(fld)
    P.geo.(fld{i}) = P0.geo.(fld{i}) + U(-tol, tol);
end
P.turb.b = P.geo.span_tt;

% mass table
n = numel(P0.mass.m);
P.mass.x = P0.mass.x + P0.mass.tol_x*(2*rand(1,n) - 1);
P.mass.m = max(P0.mass.m + P0.mass.tol_m*(2*rand(1,n) - 1), 0);
P.mass.m(P0.mass.m == 0) = 0;          % the empty station stays empty
P.mass.x(1) = max(P.mass.x(1), 0);

% engine and aerodynamic uncertainties (not fixed by the brief)
P.prop.gamma = U(1.18, 1.24);
P.prop.Tt    = U(3000, 3300);
P.prop.Mw    = U(21, 24);
P.aero.CD_scale = U(0.9, 1.1);

% launch rail pointing
P.launch.elev = P0.launch.elev + U(-0.5, 0.5);
P.launch.az   = P0.launch.az   + U(-0.5, 0.5);
end

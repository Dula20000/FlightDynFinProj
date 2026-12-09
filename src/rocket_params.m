function P = rocket_params(massRef)
%ROCKET_PARAMS Nominal TREL rocket definition for the ASE 367K term project.
%   P = rocket_params()        uses the mass table measured from the aft end
%                              (as written in the project brief).
%   P = rocket_params('nose')  reads the same mass table as measured from
%                              the nose tip (sensitivity case).
%
%   Conventions: all lengths in metres, measured from the AFT end of the
%   rocket (nozzle exit plane) unless the field name ends in _nose.

if nargin < 1, massRef = 'aft'; end

%% Geometry (Figure 1 of the brief), nominal values, +-2 mm tolerance each
P.geo.L_nose     = 1.2;    % nose cone length
P.geo.L_body     = 6.0;    % cylindrical body length
P.geo.L_aft      = 0.8;    % engine / nozzle section behind the body
P.geo.d          = 0.4;    % body diameter
P.geo.d_exit     = 0.25;   % nozzle exit diameter
P.geo.c_root     = 0.8;    % fin root chord
P.geo.c_tip      = 0.7;    % fin tip chord
P.geo.span_tt    = 0.8;    % fin span, tip to tip (includes body)
P.geo.fin_le_off = 1.2;    % fin root leading edge to aft end of the body
P.geo.N_fin      = 4;      % number of fins
P.geo.t_fin      = 0.01;   % fin thickness (assumed, only used for drag)
P.geo.tol        = 0.002;  % dimensional tolerance (uniform, +-)
P.geo.nose_shape = 'ogive';

%% Mass distribution (brief table), +-2 mm location, +-0.1 kg mass
P.mass.x = [0 0.3 0.7 1.1 1.2 2.2 2.3 2.9 3.1 3.3 3.4 ...
            4 4.2 4.3 4.9 6 6.5 6.7 6.9 7.1 7.6];
P.mass.m = [0 20 25 25 20 25 70 1 10 15 1 ...
            20 120 1 50 5 1 5 5 10 10];
P.mass.ref = massRef;
P.mass.tol_x = 0.002;
P.mass.tol_m = 0.1;
% Lumped masses are modelled as solid disks of this radius for roll inertia
P.mass.r_gyr = 0.18;

% Propellant: the two largest concentrated masses inside the tank section
% are taken as the oxidiser (120 kg at 4.2 m) and fuel (70 kg at 2.3 m)
% loads, consistent with a LOX/ethanol vehicle of the TREL type (O/F ~1.7).
% Both drain at a constant O/F, so each burns proportionally.
P.mass.prop_idx = [13 7];

%% Propulsion
P.prop.T_sl   = 15.5e3;    % sea-level static thrust [N]
P.prop.eps    = 25;        % nozzle exit-to-throat area ratio
P.prop.p_e    = 101325;    % perfectly expanded at sea level [Pa]
% Uncertain combustion properties (sampled in the Monte Carlo)
P.prop.gamma  = 1.21;      % exhaust specific heat ratio, U[1.18, 1.24]
P.prop.Tt     = 3150;      % chamber total temperature [K], U[3000, 3300]
P.prop.Mw     = 22.5;      % exhaust molar mass [kg/kmol], U[21, 24]

%% Aerodynamics
P.aero.CD_scale = 1.0;     % multiplier on the zero-lift drag table, U[0.9, 1.1]
P.aero.jet_damping = true; % include jet damping moment

%% Launch (DKR-Texas Memorial Stadium, midfield on the 50-yard line)
P.launch.lat   = 30.28370;  % deg
P.launch.lon   = -97.73255; % deg
P.launch.h     = 166;       % m above the WGS-84 ellipsoid (approx. field level)
P.launch.elev  = 86;        % rail elevation angle [deg], +-0.5 deg
P.launch.az    = 90;        % rail azimuth, deg clockwise from north (east)
P.launch.rail  = 10;        % rail length [m]

%% Turbulence
P.turb.severity = 'moderate';  % 'light' | 'moderate' | 'severe' | 'none'
P.turb.b        = P.geo.span_tt; % reference span used by the rotary gust filters

%% Simulation
P.sim.dt       = 0.01;     % integration step [s]
P.sim.t_max    = 200;      % hard stop [s]
P.sim.h_target = 35e3;     % target altitude [m]
P.sim.stop_at_target = true;
end

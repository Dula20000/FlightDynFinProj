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
P.geo.d_exit     = 0.154;  % nozzle exit diameter (Canvas update)
P.geo.d_throat   = 0.081;  % nozzle throat diameter (Canvas update)
P.geo.c_root     = 0.8;    % fin root chord
P.geo.c_tip      = 0.7;    % fin tip chord
P.geo.span_tt    = 0.8*sqrt(2); % fin tip-to-tip span: Figure 1 is drawn at 45 deg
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
% All masses are point masses for Iyy. The 3-D model also needs a roll
% inertia, for which each mass is treated as a disk of this radius.
P.mass.r_gyr = 0.18;

% Propellant (Canvas update): fuel = 70 kg at 2.3 m, oxidiser = 120 kg at
% 4.2 m. Both are point masses that drain in proportion to the mass flow, so
% mass, CG and Iyy all change during the burn.
P.mass.prop_idx = [13 7];

%% Propulsion
P.prop.T_sl   = 15.5e3;    % sea-level static thrust [N]
P.prop.p_e    = 101325;    % exit pressure, perfectly expanded at sea level [Pa]
P.prop.gamma  = 1.23;      % exhaust specific heat ratio (Canvas update)
P.prop.Tt     = 2800;      % effective chamber temperature [K]
P.prop.Mw     = 23;        % exhaust molar mass [kg/kmol]
% Area ratio from the two nozzle diameters (3.615); 100% nozzle efficiency

%% Aerodynamics
P.aero.CD_scale = 1.0;     % multiplier on the Barrowman drag build-up
P.aero.rough   = 20e-6;    % surface roughness height [m] (smooth paint)
P.aero.jet_damping = true; % include jet damping moment

%% Launch (DKR-Texas Memorial Stadium, midfield on the 50-yard line)
P.launch.lat   = 30.28370;  % deg
P.launch.lon   = -97.73255; % deg
P.launch.h     = 166;       % m above the WGS-84 ellipsoid (approx. field level)
P.launch.tilt_e = 0;       % rail tilt toward east from vertical [deg], +-0.5 deg
P.launch.tilt_n = 0;       % rail tilt toward north [deg] (3-D only), +-0.5 deg
P.launch.rail  = 10;        % rail length [m]

%% Turbulence
P.turb.severity = 'moderate';  % 'light' | 'moderate' | 'severe' | 'none'
% Canvas update: q (and r) gusts use the rocket length, p uses the fin span
P.turb.b_qr     = P.geo.L_nose + P.geo.L_body + P.geo.L_aft;
P.turb.b_p      = P.geo.span_tt;

%% Simulation
P.sim.dt       = 0.02;     % integration step [s] (0.01 changes apogee by < 10 m)
P.sim.t_max    = 300;      % hard stop [s]
P.sim.h_target = 35e3;     % target altitude [m]
P.sim.stop_at_target = false;  % fly to apogee (Canvas update)
P.sim.eotvos   = true;     % keep the in-plane 2 w cos(lat) v_east vertical term
end

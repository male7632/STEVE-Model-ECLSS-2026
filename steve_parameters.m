function p = steve_parameters()
% STEVE_PARAMETERS  Parameters for the integrated 1-D STEVE bed model.
%
% Covers adsorption, momentum, bed/wall energy, the instantaneous vacuum
% switch, and reverse-flow desorption. All values use SI units unless noted.
%
% CAUTIONS:
% - kLDF, thermal properties, and regeneration power are trial values.
% - dParticle is a FITTED EFFECTIVE HYDRAULIC diameter, not a verified
%   physical zeolite-bead diameter.
% - The full-cycle driver replaces N and the inlet/outlet conditions with
%   values selected for its run and with measured STEVE cycle-3 data.
% - Heat of adsorption/desorption and external wall losses are off by
%   default, consistent with the simplified baseline model.
%
%% Universal constants and bed geometry
p.R          = 8.314462618;        % J/(mol*K), ideal gas constant
p.MW_CO2     = 44.01e-3;           % kg/mol
p.MWgas      = 0.02897;            % kg/mol, nominal dry-air mixture
p.L          = 0.508;              % m, bed length (20 in)
p.D          = 0.902*0.0254;       % m, bed INSIDE diameter (0.902 in)
p.epsilon    = 0.499;              % -, bed void fraction
p.mSorbent   = 0.1105;             % kg, zeolite 13X mass
p.rhoSolid   = 1054;               % kg/m^3, reference solid density
p.A          = pi*p.D^2/4;         % m^2, free-flow cross-sectional area
p.Vbed       = p.A*p.L;            % m^3, bed internal volume
p.Vvoid      = p.epsilon*p.Vbed;    % m^3, gas void volume

%% Numerical grid
% Legacy standalone default; full-cycle runner explicitly sets N.
p.N          = 10;                 % -, axial finite volumes
p.dz         = p.L/p.N;            % m, axial cell length
p.mCell      = p.mSorbent/p.N;     % kg zeolite per cell
p.VgasCell   = p.Vvoid/p.N;        % m^3 gas void per cell
p.Pscale     = 1e5;                % Pa per normalized pressure state

%% Nominal operating conditions and cycle times
p.Tads       = 294.0;              % K, reference adsorption temperature
p.Tdes       = 473.15;             % K, 200 deg C regeneration target
p.T_ambient  = 294.0;              % K, reference for sensible-energy ledger
p.T_feed     = 294.0;              % K, incoming adsorption air
p.T_backflow = 294.0;              % K, reverse-flow boundary fallback
p.Pads       = 101325.0;           % Pa, near-atmospheric reference
p.Pout_ads   = 101325.0;           % Pa, adsorption outlet boundary (nominal)
p.Pdes       = 20.0*133.322368;   % Pa, nominal 20 Torr vacuum boundary
p.yCO2       = 0.003;              % mol/mol, nominal 0.3 vol% inlet CO2
p.yCO2_backflow = 0.0;             % mol/mol, vacuum-boundary backflow
p.Qstd       = 8e-3/60;            % m^3/s, 8 standard L/min
p.Tstd       = 273.15;             % K, assumed standard temperature
p.Pstd       = 101325.0;           % Pa, assumed standard pressure
p.nDotIn     = p.Pstd*p.Qstd/(p.R*p.Tstd); % mol/s
p.tAds       = 80*60;              % s, adsorption half-cycle
p.tDes       = 80*60;              % s, desorption half-cycle
p.rampRate   = 5/60;               % K/s, LEGACY prescribed T ramp

%% Adsorption equilibrium and kinetics
% Single-site Langmuir reference coefficients; not calibrated to cycle 3.
p.qMax       = 4.960;              % mol CO2 / kg zeolite
p.b0         = 1.1847e-7;          % 1/kPa, pre-exponential factor
p.EoverR     = 4553;               % K, temperature dependence
p.kLDF       = 0.020;              % 1/s, trial kinetic coefficient

%% Momentum and viscosity
p.muGas      = 1.81e-5;            % Pa*s, dry air near Tads
p.tempDependentViscosity = true;   % use Sutherland approximation
p.dParticle  = 1.184e-3;           % m, calibrated EFFECTIVE hydraulic size
p.Kvisc      = 150*(1-p.epsilon)^2 / ...
               (p.epsilon^3*p.dParticle^2);
p.Kinert     = 1.75*(1-p.epsilon) / ...
               (p.epsilon^3*p.dParticle);

%% Wall geometry and thermal properties
p.t_wall     = 0.0012446;          % m, nominal wall thickness (0.049 in)
p.D_total    = p.D+2*p.t_wall;     % m, outer tube diameter (1 in)
p.A_wall     = pi*(p.D_total^2-p.D^2)/4; % m^2, wall cross-section
p.Cp_z       = 920.0;              % J/(kg*K), zeolite heat capacity (trial)
p.Cp_g       = 1010.6;             % J/(kg*K), gas heat capacity (REQUIRED)
p.rho_wall   = 7900.0;             % kg/m^3, assumed stainless-steel wall
p.Cp_wall    = 500.0;              % J/(kg*K), assumed wall heat capacity
p.k_eff      = 0.50;               % W/(m*K), effective bed conduction
p.k_wall     = 16.0;               % W/(m*K), axial wall conduction
p.h_int      = 45.0;               % W/(m^2*K), bed/wall heat exchange
p.h_ext      = 0.0;                % W/(m^2*K), adiabatic external baseline
p.zTC        = [0.1651;0.254;0.3429]; % m, TC2/TC3/TC4 positions

%% Sorption heat and prescribed external heat input
% Magnitude is positive. Signed qdot makes adsorption exothermic and
% desorption endothermic when enabled in the thermal RHS.
p.heatAdsorption_J_mol = 36000.0;   % J/mol CO2, trial heat magnitude
p.includeHeatOfAdsorption = false; % adsorption baseline: neglected
p.includeDesorptionHeat  = false;  % desorption baseline: neglected
p.Q_extern_bed = 0.0;              % W/cell, direct bed heating disabled

%% Regeneration power supplied to WALL (heater hardware not modeled)
p.Qregen_total_W = 35.0;           % W, trial total maximum power
p.heaterTaper_K  = 8.0;            % K, smooth taper near Tdes

end

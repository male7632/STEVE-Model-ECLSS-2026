function results = steve_sensitivity_full_cycle(N,regenPower_W,adsOverrides,flowSLPM,hydDiameter_m,caseID)
% STEVE_SENSITIVITY_FULL_CYCLE  Internal sensitivity driver: derived from the validated full-cycle solver.
%
%   See run_steve_parameter_sensitivity for public entry point.
%   Identical coupled physical equations; no standalone figures per trial.
%   Optional hydraulic diameter is applied before initial pressure initialization.
%   Effective diameter is an ERGUN FITTING PARAMETER, not bead diameter.
%
%   Historical examples from source runner:
%   results = run_steve_integrated_full_cycle;      % N=160
%   results = run_steve_integrated_full_cycle(80);  % development
%   results = run_steve_integrated_full_cycle(320); % finer-grid check
%   results = run_steve_integrated_full_cycle(180,23); % 23 W trial
%   results = run_steve_integrated_full_cycle(180,35); % 35 W baseline
%   results = run_steve_integrated_full_cycle(180,23, ...
%       struct('qMax',6.0,'kLDF',0.02)); % selected adsorption trial
%   results = run_steve_integrated_full_cycle(180,23, ...
%       struct('qMax',5.952,'kLDF',0.02),6); % reduced airflow, 6 SLPM
%   results = run_steve_integrated_full_cycle(360,23, ...
%       struct('qMax',5.952,'kLDF',0.02),6,true); % partitioned desorption
% With an override, each result is saved in a separate named folder.
% IMPORTANT: optional flow override is applied BEFORE initial Ergun
% pressure profile is constructed. Existing 1/2/3-argument calls continue
% to use the measured Jan 20 inlet-flow median.
%
% 0-80 min: fully coupled adsorption mass, Ergun momentum, bed/wall energy.
% At 80 min: idealized instantaneous reset to ~20 Torr; the vented gas and
% sensible energy are explicitly recorded. T, Tw, q and y are retained.
% 80-160 min: fixed vacuum at original inlet, opposite end sealed; signed
% reverse gas flow, desorption kinetics, bounded prescribed WALL heating.
%
% Limits: vacuum pump and heater dynamics are NOT simulated. The thermal
% equations are Cp-based and not a complete gas/sorbent first-law model.
% Thermal and LDF parameters are trial; pressure hydraulic size was fitted
% on the same measured cycle 3 used for adsorption comparisons.

if nargin<1 || isempty(N),N=160;end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
usePowerOverride = (nargin>=2 && ~isempty(regenPower_W));
if usePowerOverride
    validateattributes(regenPower_W,{'numeric'}, ...
        {'real','finite','nonnegative','scalar'});
end
% Optional adsorption-chemistry changes affect BOTH adsorption and desorption.
% Keep all other values (thermal, hydraulic, initial state, inlet) fixed.
if nargin<3 || isempty(adsOverrides), adsOverrides=struct(); end
assert(isstruct(adsOverrides) && isscalar(adsOverrides), ...
    'adsOverrides must be a scalar struct.');
allowedAdsFields={'qMax','kLDF'};
overrideKeys=fieldnames(adsOverrides);
useAdsOverride=~isempty(overrideKeys);
assert(all(ismember(overrideKeys,allowedAdsFields)), ...
    'Only qMax and kLDF may be overridden in the full-cycle study.');
for kk=1:numel(overrideKeys)
    key=overrideKeys{kk};
    validateattributes(adsOverrides.(key),{'numeric'},...
        {'scalar','real','finite','positive'});
end
% An exact inlet-flow scenario overrides the measured Jan 20 median.
% Flow is defined at the same standard conditions as p.Qstd (SLPM).
useFlowOverride = (nargin>=4 && ~isempty(flowSLPM));
if useFlowOverride
    validateattributes(flowSLPM,{'numeric'}, ...
        {'scalar','real','finite','positive'});
else
    flowSLPM=[];
end
if nargin<5 || isempty(hydDiameter_m), hydDiameter_m=1.184e-3; end
validateattributes(hydDiameter_m,{'numeric'},...
    {'scalar','real','finite','positive'},mfilename,'hydDiameter_m');
if nargin<6 || isempty(caseID), caseID='baseline'; end
assert(ischar(caseID) && ~isempty(regexp(caseID,'^[A-Za-z0-9_]+$','once')), ...
    'caseID must contain only letters, numbers or underscores.');
% The calibrated partitioned method is required for computational speed.
% We never bypass its existing conservation checks.
fastDesorption=true;
folder=fileparts(mfilename('fullpath'));
data=readtable(fullfile(folder,'steve_cycle3_measured_1min.csv'));
[p,xAds0,z]=setup_full_cycle(N,data,flowSLPM,hydDiameter_m);
if usePowerOverride
    % Override AFTER setup_full_cycle (which supplies the 35 W default).
    p.Qregen_total_W = regenPower_W;
end
for kk=1:numel(overrideKeys)
    key=overrideKeys{kk};
    p.(key)=adsOverrides.(key);
end
base=5*N+2;
energyMeterCount=5;
assert(numel(xAds0)==base);

% Energy bookkeeping integrated alongside the ADSORPTION ODE.
J=blkdiag(steve_integrated_jpattern(N),sparse(energyMeterCount,energyMeterCount));
J(base+(1:energyMeterCount),1:5*N)=1;
opts=odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15,'JPattern',J);
tspanA=(0:30:p.tAds)';
fprintf('\nSTEVE FULL-CYCLE: MASS + MOMENTUM + ENERGY\n');
fprintf('-------------------------------------------------------\n');
fprintf('N=%d, LDF trial k=%.4g s^-1, hydraulic effective d=%.3f mm\n',...
    N,p.kLDF,1e3*p.dParticle);
fprintf('Desorption: 20 Torr vacuum, sealed rear, max %.1f W prescribed wall heating\n',...
    p.Qregen_total_W);
fprintf('Equilibrium qMax=%.5g mol/kg; LDF k=%.5g 1/s\n',p.qMax,p.kLDF);
fprintf('Adsorption inlet: %.5f SLPM; inlet CO2: %.5f vol%%\n', ...
    p.Qstd*60*1e3, 100*p.yCO2);
tic;
[tA,xA]=ode15s(@(t,x)steve_integrated_energy_audit_rhs(t,x,p),...
    tspanA,[xAds0;zeros(energyMeterCount,1)],opts);
timeAds=toc;

% Explicit pressure-switch accounting.
[xD0,vent]=steve_full_cycle_switch(xA(end,1:base)',p);
pDes=p;
pDes.includeHeatOfAdsorption=p.includeDesorptionHeat;  % off by default
pDes.Q_extern_bed=0; % desorption power is injected into wall, not bed

tspanD=(0:30:p.tDes)';
tic;
if fastDesorption
    [tD,xD]=steve_fast_desorption_solve(xD0,pDes,tspanD,opts);
else
    [tD,xD]=ode15s(@(t,x)steve_integrated_desorption_rhs(t,x,pDes),...
        tspanD,xD0,opts);
end
timeDes=toc;

% Decoded state vectors.
PA=xA(:,1:N)*p.Pscale; yA=xA(:,N+1:2*N);
qA=xA(:,2*N+1:3*N); TA=xA(:,3*N+1:4*N);
TwA=xA(:,4*N+1:5*N);
PD=xD(:,1:N)*p.Pscale; yD=xD(:,N+1:2*N);
qD=xD(:,2*N+1:3*N); TD=xD(:,3*N+1:4*N);
TwD=xD(:,4*N+1:5*N);

% Actual adsorption outlet y from the EOS/flow interfaces.
yOut=zeros(size(tA));
for i=1:numel(tA)
    [~,dA]=steve_integrated_adsorption_rhs(tA(i),xA(i,1:base)',p);
    if dA.F(end)<=0
        yOut(i)=NaN;
    else
        yOut(i)=100*dA.Fco2(end)/dA.F(end);
    end
end

% Desorption exhaust sign is reported positive out of the vacuum port.
Fvac=zeros(size(tD)); yVac=NaN(size(tD)); Qheater=zeros(size(tD));
for i=1:numel(tD)
    [~,dD]=steve_integrated_desorption_rhs(tD(i),xD(i,:)',pDes);
    Fvac(i)=dD.vacuum_exhaust_mol_s;
    Qheater(i)=sum(dD.Qheater_W);
    if Fvac(i)>1e-12
        yVac(i)=100*dD.vacuum_CO2_mol_s/Fvac(i);
    end
end

% Integrated gas+sorbent inventories, including adsorbed CO2 in the
% 'total moles' quantity. All pressure/reset vent flows are counted.
[na,ca,ea]=inventories_and_sensible(PA,yA,qA,TA,TwA,p);
[nd,cd,ed]=inventories_and_sensible(PD,yD,qD,TD,TwD,p);
initialTotal=na(1);initialCO2=ca(1);
co2A=ca-initialCO2+xA(:,base-1)-p.nDotIn*p.yCO2*tA;
totA=na-initialTotal+xA(:,base)-p.nDotIn*tA;
co2D=cd-initialCO2+xA(end,base-1)+vent.CO2_mol+...
    xD(:,base-1)-p.nDotIn*p.yCO2*p.tAds;
totD=nd-initialTotal+xA(end,base)+vent.total_mol+...
    xD(:,base)-p.nDotIn*p.tAds;

% Model-consistent Cp-energy ledger. The abrupt vacuum vent is an explicit
% negative energy step. This is NOT the full compressible first law.
budgetA = xA(:,base+1)-xA(:,base+2)+xA(:,base+3)+...
          xA(:,base+4)-xA(:,base+5);
budgetD = xD(:,base+1)-xD(:,base+2)+xD(:,base+3)+...
          xD(:,base+4)-xD(:,base+5);
energyA=ea-ea(1)-budgetA;
energyD=ed-ea(1)-budgetA(end)+vent.gas_sensible_J-budgetD;

% Endpoint sanity checks.
if min(Fvac)<-1e-9
    warning('Vacuum boundary had unexpected backflow; investigate.');
end
if min([yD(:);yA(:)])< -1e-4 || max([yD(:);yA(:)])>1+1e-4
    warning('Gas CO2 mole fraction escaped physical range.');
end
if min([qA(:);qD(:)])< -1e-5
    warning('Negative solid loading. Check solver/kinetics.');
end
if max(TD(:))>p.Tdes+25 || max(TwD(:))>p.Tdes+25
    warning('Bed/wall temperature exceeded 200 C target significantly.');
end

fprintf('Adsorption outlet CO2 at 80 min:          %.5f vol%%\n',yOut(end));
fprintf('Loading after adsorption:                %.5f mol/kg\n',mean(qA(end,:)));
fprintf('Instant vacuum vent CO2 / total:         %.6g / %.6g mol\n',...
    vent.CO2_mol,vent.total_mol);
fprintf('Instant vacuum sensible-energy removal:  %.3f J\n',vent.gas_sensible_J);
fprintf('Desorption final loading:                %.5f mol/kg\n',mean(qD(end,:)));
fprintf('Net loading regenerated:                 %.5f mol/kg\n',...
    mean(qA(end,:)-qD(end,:)));
fprintf('Continuous vacuum exhaust CO2 / total:   %.6g / %.6g mol\n',...
    xD(end,base-1),xD(end,base));
fprintf('Desorption mean wall/bed temperature:     %.1f / %.1f C\n',...
    mean(TwD(end,:))-273.15,mean(TD(end,:))-273.15);
fprintf('Integrated prescribed wall heating:      %.2f kJ\n',...
    xD(end,base+4)/1000);
fprintf('Max full-cycle CO2 residual:             %.3e mol\n',...
    max(abs([co2A;co2D])));
fprintf('Max full-cycle total-molar residual:     %.3e mol\n',...
    max(abs([totA;totD])));
fprintf('Max full-cycle Cp-energy residual:       %.3e J\n',...
    max(abs([energyA;energyD])));
fprintf('Runtime adsorption/desorption:           %.2f / %.2f s\n',timeAds,timeDes);
fprintf('CAUTION: trials only; energy ledger checks Cp approximation, NOT full first law.\n');
if fastDesorption
    % Same thresholds as the grid-verification study; no conservation
    % checks are disabled or relaxed by the partitioned integrator.
    assert(max(abs([co2A;co2D]))<1e-7 && ...
        max(abs([totA;totD]))<1e-7 && ...
        max(abs([energyA;energyD]))<1e-3, ...
        ['Partitioned desorption failed an original conservation limit. ', ...
         'Do not use this result for grid-convergence claims.']);
    fprintf('Partitioned-desorption mass and Cp-energy checks PASSED.\n');
end

% Figures and numerical data, including BOTH conservation phases.
% Every trial has its own directory; avoid overwriting calibrated results.
flowToken=strrep(sprintf('%.3f',p.Qstd*60000),'.','p');
outDir=fullfile(folder,sprintf('results_parameter_sensitivity_N%d_flow%sSLPM',N,flowToken),caseID);
if ~exist(outDir,'dir'), mkdir(outDir); end
% Per-run figures intentionally disabled: this sweep produces comparison
% figures once all cases are complete, reducing runtime and disk clutter.

summary=table(N,p.kLDF,p.dParticle,mean(qA(end,:)),mean(qD(end,:)),...
    yOut(end),vent.CO2_mol,vent.total_mol,xD(end,base-1),...
    xD(end,base),xD(end,base+4),...
    mean(TD(end,:))-273.15,mean(TwD(end,:))-273.15,...
    max(abs([co2A;co2D])),max(abs([totA;totD])),...
    max(abs([energyA;energyD])),timeAds,timeDes,...
    'VariableNames',{'N','kLDF_s_inv','effective_hydraulic_d_m',...
    'loading_after_ads_mol_kg','loading_after_des_mol_kg',...
    'outlet_CO2_at80_volpct','instant_vent_CO2_mol','instant_vent_total_mol',...
    'vacuum_exhaust_CO2_mol','vacuum_exhaust_total_mol','heater_input_J',...
    'final_mean_bed_C','final_mean_wall_C','max_CO2_residual_mol',...
    'max_total_residual_mol','max_Cp_energy_residual_J',...
    'ads_runtime_s','des_runtime_s'});
writetable(summary,fullfile(outDir,'integrated_full_cycle_summary.csv'));

results=struct('timeAds_s',tA,'timeDes_s',tD,'z_m',z,...
    'adsorption_states',xA,'desorption_states',xD,...
    'adsorption_yout_volpct',yOut,'desorption_exhaust_mol_s',Fvac,...
    'desorption_exhaust_CO2_volpct',yVac,'heating_W',Qheater,...
    'vacuum_vent',vent,'CO2_residual_ads_mol',co2A,...
    'CO2_residual_des_mol',co2D,'total_residual_ads_mol',totA,...
    'total_residual_des_mol',totD,'Cp_energy_residual_ads_J',energyA,...
    'Cp_energy_residual_des_J',energyD,'parameters',p,'summary',summary,...
    'output_folder',outDir,'partitioned_desorption',fastDesorption);
save(fullfile(outDir,'integrated_full_cycle_results.mat'),'results','-v7.3');
fprintf('Saved sensitivity trial CSV and MAT result to:\n%s\n',outDir);
end

function [p,x0,z]=setup_full_cycle(N,data,flowSLPM,hydDiameter_m)
% Match the validated adsorption model's parameters and initial conditions.
p=steve_parameters();
p.N=N;p.dz=p.L/N;p.mCell=p.mSorbent/N;p.VgasCell=p.Vvoid/N;
p.kLDF=.020; p.dParticle=hydDiameter_m;
p.Kvisc=150*(1-p.epsilon)^2/(p.epsilon^3*p.dParticle^2);
p.Kinert=1.75*(1-p.epsilon)/(p.epsilon^3*p.dParticle);
p.tempDependentViscosity=true;
win=data.time_min>=20 & data.time_min<=75;
p.Pout_ads=1000*median(data.Pout_abs_kPa(win),'omitnan');
p.yCO2=median(data.CO2_in_volpct(win),'omitnan')/100;
p.Qstd=median(data.flow_in_SLPM(win),'omitnan')*1e-3/60;
if nargin>=3 && ~isempty(flowSLPM)
    % Change inlet molar boundary and its steady initial pressure profile
    % consistently. All other calibration conditions remain untouched.
    p.Qstd=flowSLPM*1e-3/60;
end
p.nDotIn=p.Pstd*p.Qstd/(p.R*p.Tstd);
p.t_wall=0.0012446;p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920;p.Cp_g=1010.6;p.k_eff=.5;
p.h_int=45;p.h_ext=0;p.k_wall=16;
p.rho_wall=7900;p.Cp_wall=500;
p.T_feed=294;p.T_backflow=294;p.T_ambient=294;
p.includeHeatOfAdsorption=false;
p.includeDesorptionHeat=false; % professor's simplifying model; sensitivity later
p.heatAdsorption_J_mol=36000;p.Q_extern_bed=0;
p.Qregen_total_W=35;       % TRIAL prescribed max wall heating [W]
p.heaterTaper_K=8;        % smooth shutoff near 200 C [K]
p.zTC=[.1651;.254;.3429];

z=((1:N)'-0.5)*p.dz;
TC0=[data.TC2_C(1);data.TC3_C(1);data.TC4_C(1)]+273.15;
Tw0=interp1(p.zTC,TC0,z,'linear','extrap');
T0=Tw0;
% Steady Ergun profile at adsorption start, local temperatures.
P0=zeros(N,1);P_right=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T0(i),p);
    a=p.Kvisc*mu/p.A;b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T0(i)*(a*p.nDotIn+b*p.nDotIn^2);
    P0(i)=sqrt(P_right^2+K*p.dz);
    P_right=sqrt(P0(i)^2+K*p.dz);
end
q0=0.03722*ones(N,1); % trial residual inherited from earlier model
x0=[P0/p.Pscale;zeros(N,1);q0;T0;Tw0;0;0];
end

function [ntot,nco2,energy] = inventories_and_sensible(P,y,q,T,Tw,p)
ng=p.VgasCell.*P./(p.R.*T);
ntot=sum(ng,2)+p.mCell*sum(q,2);
nco2=sum(ng.*y,2)+p.mCell*sum(q,2);
Tref=p.T_ambient;
Cwall=p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
energy=sum(ng.*(p.MWgas*p.Cp_g).*(T-Tref),2)+...
       p.mCell*p.Cp_z*sum(T-Tref,2)+Cwall*sum(Tw-Tref,2);
end

function r = steve_adsorption_trial(N, overrides)
% STEVE_ADSORPTION_TRIAL  Adsorption-only version of the validated full-cycle setup.
%
%   r = steve_adsorption_trial(180);                          % nominal
%   r = steve_adsorption_trial(180,struct('qMax',6.0));
%   r = steve_adsorption_trial(180,struct('kLDF',0.04));
%
% Adsorption kinetics and equilibrium parameters are the ONLY available
% overrides. The baseline inlet/outlet conditions, geometry, Ergun
% resistance, thermal equations, initial q, and sensor reference are
% precisely copied from run_steve_integrated_full_cycle (Nov 2026).
% In particular, q0=0.03722 mol/kg is FIXED across trials. This is an
% assumption, not a calibrated sorbent initial condition.
%
% State/ledger: 5*N+2 physical/molar variables + 5 Cp-energy meters.
% Cp energy accounting verifies numerical implementation, NOT the full
% compressible adsorption thermodynamic first law.

if nargin<1 || isempty(N), N=180; end
if nargin<2 || isempty(overrides), overrides=struct(); end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
assert(isstruct(overrides) && isscalar(overrides), ...
    'Only a scalar struct of adsorption parameter overrides is accepted.');
keys=fieldnames(overrides);
assert(all(ismember(keys,{'qMax','kLDF'})), ...
    'Only qMax and kLDF may be overridden; do not vary other model inputs.');

root=fileparts(mfilename('fullpath'));
data=readtable(fullfile(root,'steve_cycle3_measured_1min.csv'));
p=steve_parameters();
p.N=N; p.dz=p.L/N; p.mCell=p.mSorbent/N; p.VgasCell=p.Vvoid/N;
p.kLDF=0.020;
p.dParticle=1.184e-3;
p.Kvisc=150*(1-p.epsilon)^2/(p.epsilon^3*p.dParticle^2);
p.Kinert=1.75*(1-p.epsilon)/(p.epsilon^3*p.dParticle);
p.tempDependentViscosity=true;
win=(data.time_min>=20 & data.time_min<=75);
p.Pout_ads=1000*median(data.Pout_abs_kPa(win),'omitnan');
p.yCO2=median(data.CO2_in_volpct(win),'omitnan')/100;
p.Qstd=median(data.flow_in_SLPM(win),'omitnan')*1e-3/60;
p.nDotIn=p.Pstd*p.Qstd/(p.R*p.Tstd);
p.t_wall=0.0012446; p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920; p.Cp_g=1010.6; p.k_eff=0.50;
p.h_int=45; p.h_ext=0; p.k_wall=16;
p.rho_wall=7900; p.Cp_wall=500;
p.T_feed=294; p.T_backflow=294; p.T_ambient=294;
p.includeHeatOfAdsorption=false;
p.includeDesorptionHeat=false;
p.heatAdsorption_J_mol=36000; p.Q_extern_bed=0;
p.Qregen_total_W=23; % held fixed; adsorption has NO heating input
p.heaterTaper_K=8;
p.zTC=[.1651;.254;.3429];

for j=1:numel(keys)
    k=keys{j};
    validateattributes(overrides.(k),{'numeric'},...
        {'scalar','real','finite','positive'});
    p.(k)=overrides.(k);
end

z=((1:N)'-0.5)*p.dz;
TC0=[data.TC2_C(1);data.TC3_C(1);data.TC4_C(1)]+273.15;
Tw0=interp1(p.zTC,TC0,z,'linear','extrap');
T0=Tw0;
P0=zeros(N,1);P_right=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T0(i),p);
    a=p.Kvisc*mu/p.A; b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T0(i)*(a*p.nDotIn+b*p.nDotIn^2);
    P0(i)=sqrt(P_right^2+K*p.dz);
    P_right=sqrt(P0(i)^2+K*p.dz);
end
q0=0.03722*ones(N,1);
x0=[P0/p.Pscale;zeros(N,1);q0;T0;Tw0;0;0];
base=5*N+2;
meterCount=5;
J=blkdiag(steve_integrated_jpattern(N),sparse(meterCount,meterCount));
J(base+(1:meterCount),1:5*N)=1;
opts=odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15,'JPattern',J);
tspan=(0:30:p.tAds)';
[t,X]=ode15s(@(tt,xx)steve_integrated_energy_audit_rhs(tt,xx,p),...
    tspan,[x0;zeros(meterCount,1)],opts);

P=X(:,1:N)*p.Pscale;
y=X(:,N+1:2*N);
q=X(:,2*N+1:3*N);
T=X(:,3*N+1:4*N);
Tw=X(:,4*N+1:5*N);
outCO2=NaN(size(t));
dP=NaN(size(t));
for i=1:numel(t)
    [~,d]=steve_integrated_adsorption_rhs(t(i),X(i,1:base)',p);
    if d.F(end)>0
        outCO2(i)=100*d.Fco2(end)/d.F(end);
    end
    Pfirst=P(i,1); Tfirst=T(i,1);
    mu=steve_gas_viscosity(Tfirst,p);
    a=p.Kvisc*mu/p.A; b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*Tfirst*(a*p.nDotIn+b*p.nDotIn^2);
    Pin=sqrt(Pfirst^2+K*p.dz);
    dP(i)=Pin-p.Pout_ads;
end

nGas=p.VgasCell.*P./(p.R.*T);
ntot=sum(nGas,2)+p.mCell*sum(q,2);
nCO2=sum(nGas.*y,2)+p.mCell*sum(q,2);
Tref=p.T_ambient;
Cwall=p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
Estore=sum(nGas.*(p.MWgas*p.Cp_g).*(T-Tref),2)+...
    p.mCell*p.Cp_z*sum(T-Tref,2)+Cwall*sum(Tw-Tref,2);
co2Residual=nCO2-nCO2(1)+X(:,base-1)-p.nDotIn*p.yCO2*t;
totalResidual=ntot-ntot(1)+X(:,base)-p.nDotIn*t;
ledger=X(:,base+1)-X(:,base+2)+X(:,base+3)+...
       X(:,base+4)-X(:,base+5);
energyResidual=Estore-Estore(1)-ledger;
maxCO2=max(abs(co2Residual));
maxTotal=max(abs(totalResidual));
maxEnergy=max(abs(energyResidual));
assert(all(isfinite(outCO2)) && all(isfinite(dP)), ...
    'Nonfinite outlet CO2 or pressure-drop prediction.');
assert(maxCO2<1e-7 && maxTotal<1e-7 && maxEnergy<1e-3, ...
    'Adsorption-only trial failed the CO2/total/Cp-energy checks.');
assert(min(q(:))> -1e-5 && all(y(:)>=-1e-4 & y(:)<=1+1e-4), ...
    'Unphysical CO2 mole fraction or sorbent loading.');

TwallTC=interp1(z,(Tw-273.15).',p.zTC,'linear','extrap').';
r=struct('N',N,'parameters',p,'time_s',t,'time_min',t/60,...
    'z_m',z,'adsorption_states',X,'adsorption_yout_volpct',outCO2,...
    'pressure_drop_Pa',dP,'wall_TC_C',TwallTC,...
    'loading_mol_kg',mean(q,2),'CO2_residual_ads_mol',co2Residual,...
    'total_residual_ads_mol',totalResidual,...
    'Cp_energy_residual_ads_J',energyResidual,...
    'max_CO2_residual_mol',maxCO2,'max_total_residual_mol',maxTotal,...
    'max_Cp_energy_residual_J',maxEnergy,...
    'source_data','20220120 cycle 3','fixed_initial_loading_mol_kg',q0(1));
end

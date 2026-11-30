function results = run_steve_integrated_adsorption()
% Demonstration: coupled adsorption gas/sorbent/wall temperature model.
% Uses cycle 3 of measured STEVE temperatures ONLY as initial wall/bed
% conditions and as validation references (not forcing throughout).
% NO HEATER and NO DESORPTION in this first integration step.
%
% Dependencies are included with this package.

folder=fileparts(mfilename('fullpath'));
data=readtable(fullfile(folder,'steve_cycle3_measured_1min.csv'));
tExp=data.time_min(:);
window=(tExp>=20 & tExp<=75);

p=steve_parameters();
% Use smaller grid first to check integrated solver; refine afterward.
p.N=40;
p.dz=p.L/p.N;
p.mCell=p.mSorbent/p.N;
p.VgasCell=p.Vvoid/p.N;
p.kLDF=0.020;                 % TRIAL; not validated
p.dParticle=1.184e-3;         % CALIBRATED effective hydraulic size
p.Kvisc=150*(1-p.epsilon)^2/(p.epsilon^3*p.dParticle^2);
p.Kinert=1.75*(1-p.epsilon)/(p.epsilon^3*p.dParticle);
p.tempDependentViscosity=true;

% Stable measured INLET/OUTLET BCs. Switching transients NOT imposed.
p.Pout_ads=1000*median(data.Pout_abs_kPa(window),'omitnan');
p.yCO2=median(data.CO2_in_volpct(window),'omitnan')/100;
p.Qstd=median(data.flow_in_SLPM(window),'omitnan')*1e-3/60;
p.nDotIn=p.Pstd*p.Qstd/(p.R*p.Tstd);

% Thermal properties from teammate's code; wall properties are TRIAL.
p.t_wall=0.0012446;            % m
p.D_total=p.D+2*p.t_wall;      % m, nominal 0.0254
p.A_wall=pi*(p.D_total^2-p.D^2)/4; % m^2, wall annulus
p.Cp_z=920;                    % J/(kg zeolite*K)
p.Cp_g=1010.6;                 % J/(kg gas*K)
p.k_eff=0.50;                  % W/(m*K), packed-bed effective
p.h_int=45;                    % W/(m^2*K), TRIAL bed-wall
p.h_ext=0;                     % W/(m^2*K), adiabatic ambient wall
p.k_wall=16;                   % W/(m*K), TRIAL stainless steel
p.rho_wall=7900;               % kg/m^3, TRIAL stainless steel
p.Cp_wall=500;                 % J/(kg*K), TRIAL stainless steel
p.T_feed=294;                  % K, check measured inlet gas temp
p.T_backflow=p.T_feed;         % K, only if outlet backflow
p.T_ambient=294;               % K; h_ext=0 in this baseline
p.includeHeatOfAdsorption=false; % professor's simplifying assumption
p.heatAdsorption_J_mol=36000;  % J/mol, only used if enabled
p.Q_extern_bed=0;              % W/cell; not modeling heaters

N=p.N;
z=((1:N)'-0.5)*p.dz;
p.zTC=[0.1651;0.2540;0.3429]; % m, teammate's TC locations

% PROVISIONAL initial thermal conditions: assume sorbent + gas and wall
% have same axial T at adsorption switch. This is NOT a measurement of
% internal sorbent temperature; it must be tested for uncertainty.
TwallTC0=[data.TC2_C(1); data.TC3_C(1); data.TC4_C(1)]+273.15;
Tw0=interp1(p.zTC,TwallTC0,z,'linear','extrap');
T0=Tw0;

% Pressure initialized at a local, nominal Ergun equilibrium at time 0.
P0=zeros(N,1); P_right=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T0(i),p);
    a=p.Kvisc*mu/p.A;
    b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T0(i)*(a*p.nDotIn+b*p.nDotIn^2);
    P0(i)=sqrt(P_right^2+K*p.dz);
    P_right=sqrt(P0(i)^2+K*p.dz);
end

% Uniform q0 trial. Keep gas CO2-free at switch for baseline comparison.
q0=0.03722*ones(N,1);     % mol/kg, prior model's TRIAL residual
x0=[P0/p.Pscale;zeros(N,1);q0;T0;Tw0;0;0];

% Integrate all 5N + 2 states together with ode15s.
tGrid=(0:30:p.tAds)';
opts=odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15, ...
           'JPattern',steve_integrated_jpattern(N));
tic;
[t,x]=ode15s(@(tt,xx)steve_integrated_adsorption_rhs(tt,xx,p), ...
             tGrid,x0,opts);
runtime=toc;

P=x(:,1:N)*p.Pscale;
y=x(:,N+1:2*N);
q=x(:,2*N+1:3*N);
T=x(:,3*N+1:4*N);
Tw=x(:,4*N+1:5*N);
nt=numel(t);
Fout=zeros(nt,1);
yOut=zeros(nt,1);
DP=zeros(nt,1);
TwTC=zeros(nt,3);
for it=1:nt
    [~,d]=steve_integrated_adsorption_rhs(t(it),x(it,:)',p);
    Fout(it)=d.F(end);
    if Fout(it)<=0
        error('Model reversed outlet flow at time %.1f minutes.',t(it)/60);
    end
    yOut(it)=100*d.Fco2(end)/Fout(it);
    mu=steve_gas_viscosity(T(it,1),p);
    a=p.Kvisc*mu/p.A;
    b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T(it,1)*(a*p.nDotIn+b*p.nDotIn^2);
    Pin=sqrt(P(it,1)^2+K*p.dz);
    DP(it)=Pin-p.Pout_ads;
    TwTC(it,:)=interp1(z,Tw(it,:)',p.zTC,'linear','extrap')';
end

nGas=p.VgasCell*P./(p.R*T);
nTotalStored=sum(nGas,2)+p.mCell*sum(q,2);
nCO2Stored=sum(nGas.*y,2)+p.mCell*sum(q,2);
Rtotal=nTotalStored-nTotalStored(1)+x(:,5*N+2)-p.nDotIn*t;
RCO2=nCO2Stored-nCO2Stored(1)+x(:,5*N+1)-p.nDotIn*p.yCO2*t;

% RMSE is diagnostic: external CO2 sensor switching transient is unmodeled.
yPredExp=interp1(t/60,yOut,tExp,'linear');
win=(tExp>=20 & tExp<=75) & isfinite(data.CO2_out_volpct);
rmseCO2=sqrt(mean((yPredExp(win)-data.CO2_out_volpct(win)).^2));
dpPredExp=interp1(t/60,DP,tExp,'linear');
winDP=(tExp>=30 & tExp<=75) & isfinite(data.bed_dP_Pa);
rmseDP=sqrt(mean((dpPredExp(winDP)-data.bed_dP_Pa(winDP)).^2));

fprintf('\nSTEVE FULLY COUPLED ADSORPTION: MASS + MOMENTUM + ENERGY\n');
fprintf('-------------------------------------------------------\n');
fprintf('Number of cells: %d; trial LDF: %.4g s^-1\n',N,p.kLDF);
fprintf('Predicted outlet CO2 at 80 min: %.5f vol%%\n',yOut(end));
fprintf('Measured outlet CO2 at 80 min: %.5f vol%%\n',data.CO2_out_volpct(end));
fprintf('CO2 RMSE 20-75 min: %.5f vol%%\n',rmseCO2);
fprintf('Model dP at 80 min: %.1f Pa; pressure RMSE 30-75 min: %.1f Pa\n',DP(end),rmseDP);
fprintf('Max CO2 residual: %.3e mol\n',max(abs(RCO2)));
fprintf('Max total residual: %.3e mol\n',max(abs(Rtotal)));
fprintf('Runtime: %.2f s\n',runtime);
fprintf('IMPORTANT: wall material properties and thermal initial states are TRIAL.\n');

outDir=fullfile(folder,'results_integrated');
if ~exist(outDir,'dir'),mkdir(outDir);end

f=figure('Name','STEVE integrated adsorption validation','Color','w');
subplot(2,2,1);hold on;
plot(tExp,data.CO2_out_volpct,'Color',[.55 .55 .55]);
plot(t/60,yOut,'LineWidth',1.5);
xlim([0 80]); ylim([0 .35]); grid on;
xlabel('Time [min]');ylabel('CO2 [vol%]');
title('Downstream CO2: measured vs model');
legend('Measurement','Integrated model','Location','best');

subplot(2,2,2);hold on;
plot(tExp,data.bed_dP_Pa,'Color',[.55 .55 .55]);
plot(t/60,DP,'LineWidth',1.6);
xlim([0 80]);grid on;
xlabel('Time [min]');ylabel('Pressure drop [Pa]');
title('Bed differential pressure');
legend('Measurement','Model','Location','best');

subplot(2,2,3);hold on;
measTw=[data.TC2_C,data.TC3_C,data.TC4_C];
for j=1:3
    plot(tExp,measTw(:,j),'--','LineWidth',1.0);
    plot(t/60,TwTC(:,j)-273.15,'LineWidth',1.4);
end
xlim([0 80]);grid on;
xlabel('Time [min]');ylabel('Wall temperature [C]');
title('Wall thermocouples: dashed measured, solid predicted');
legend('TC2 measured','TC2 modeled','TC3 measured','TC3 modeled', ...
       'TC4 measured','TC4 modeled','Location','best');

subplot(2,2,4);hold on;
plot(t/60,mean(T,2)-273.15,'LineWidth',1.6);
plot(t/60,mean(Tw,2)-273.15,'LineWidth',1.6);
xlim([0 80]);grid on;
xlabel('Time [min]');ylabel('Temperature [C]');
title('Predicted mean bed and wall temperatures');
legend('Gas + sorbent','Wall','Location','best');
saveas(f,fullfile(outDir,'integrated_adsorption_comparison.png'));

f=figure('Name','STEVE integrated matter conservation','Color','w');
subplot(2,1,1);plot(t/60,RCO2);grid on;
xlabel('Time [min]');ylabel('CO2 residual [mol]');
title('Coupled CO2 conservation');
subplot(2,1,2);plot(t/60,Rtotal);grid on;
xlabel('Time [min]');ylabel('Total residual [mol]');
title('Coupled total molar conservation');
saveas(f,fullfile(outDir,'integrated_conservation.png'));

results=struct('time_s',t,'z_m',z,'P_Pa',P,'yCO2',y,'q_mol_kg',q, ...
               'T_K',T,'Tw_K',Tw,'CO2out_volpct',yOut,'dP_Pa',DP, ...
               'R_CO2_mol',RCO2,'R_total_mol',Rtotal,'parameters',p, ...
               'runtime_s',runtime,'RMSE_CO2_volpct',rmseCO2, ...
               'RMSE_dP_Pa',rmseDP);
end

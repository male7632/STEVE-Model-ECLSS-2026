function study = run_steve_reduced_airflow_study(N, nominalSLPM, faultSLPM)
% RUN_STEVE_REDUCED_AIRFLOW_STUDY  Calibrated STEVE 8 vs 6 SLPM fault test.
%
%   study = run_steve_reduced_airflow_study(180);
%   study = run_steve_reduced_airflow_study(180,8,6);
%
% Controlled numerical experiment: change ONLY the standard volumetric
% inlet flow. Both 160-minute, fully coupled runs use:
%   qMax = 5.952 mol/kg; kLDF = 0.020 1/s; effective hydraulic d = 1.184mm
%   23 W max effective regeneration heating; 20 Torr reverse-flow vacuum.
% Flow is changed before computing the initial steady Ergun profile.
% The Jan 20 calibrated CO2 inlet, outlet pressure, temperatures, initial
% sorbent loading and all other model terms are identical.
%
% NOT an experimentally validated 6 SLPM prediction. Model assumes constant
% inlet CO2 mole fraction; inlet CO2 molar delivery scales with airflow.
% The Cp energy ledger does not verify the complete first law.

if nargin < 1 || isempty(N), N=180; end
if nargin < 2 || isempty(nominalSLPM), nominalSLPM=8; end
if nargin < 3 || isempty(faultSLPM), faultSLPM=6; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
validateattributes(nominalSLPM,{'numeric'},...
    {'scalar','real','finite','positive'});
validateattributes(faultSLPM,{'numeric'},...
    {'scalar','real','finite','positive'});
assert(faultSLPM<nominalSLPM,'Fault flow must be below nominal flow.');

root=fileparts(mfilename('fullpath'));
outDir=fullfile(root,sprintf('results_reduced_airflow_%g_vs_%gSLPM_N%d',...
    nominalSLPM,faultSLPM,N));
if ~exist(outDir,'dir'), mkdir(outDir); end

fprintf('\nSTEVE CALIBRATED REDUCED-AIRFLOW FAULT STUDY\n');
fprintf('-----------------------------------------------------\n');
fprintf('Grid N=%d; nominal=%.3f SLPM; fault=%.3f SLPM (%.2f%% reduction)\n',...
    N,nominalSLPM,faultSLPM,100*(1-faultSLPM/nominalSLPM));
fprintf('qMax=5.952 mol/kg, kLDF=0.020 1/s, heat=23 W, d_hyd=1.184 mm\n');
fprintf('Only inlet standard volume flow differs between runs.\n');

% Run pre-existing regression checks, but do not retune any parameters.
test_steve_energy_rhs;
test_steve_energy_budget_identity;
test_steve_full_cycle_switch;
test_steve_desorption_rhs;

calibrated=struct('qMax',5.952,'kLDF',0.020);
nominal=run_steve_integrated_full_cycle(N,23,calibrated,nominalSLPM);
fault=run_steve_integrated_full_cycle(N,23,calibrated,faultSLPM);

% Verify that calibrated settings are locked and the inlet actually changed.
pN=nominal.parameters; pF=fault.parameters;
assert(abs(pN.Qstd*60000-nominalSLPM)<1e-9 && ...
       abs(pF.Qstd*60000-faultSLPM)<1e-9,...
       'The simulation did not apply the expected inlet SLPM override.');
assert(abs(pN.nDotIn/pF.nDotIn-nominalSLPM/faultSLPM)<1e-11,...
    'Molar-flow boundary does not scale with SLPM.');
locked={'qMax','kLDF','dParticle','Qregen_total_W','Pdes',...
    'Pout_ads','yCO2','h_int','h_ext','k_eff','k_wall',...
    'mSorbent','Vvoid','tAds','tDes','heaterTaper_K'};
for i=1:numel(locked)
    k=locked{i};
    assert(isequal(pN.(k),pF.(k)),...
        'Unexpected change in locked model parameter: %s',k);
end
assert(abs(pN.qMax-5.952)<1e-12 && abs(pN.kLDF-0.020)<1e-12);
assert(abs(pN.dParticle-1.184e-3)<1e-12 && ...
       abs(pN.Qregen_total_W-23)<1e-12);
assert(isequal(nominal.timeAds_s,fault.timeAds_s) && ...
       isequal(nominal.timeDes_s,fault.timeDes_s),...
       'Case time arrays differ.');

[mN,dN]=summarize_case(nominal,'Nominal');
[mF,dF]=summarize_case(fault,'Reduced flow');
caseSummary=[mN;mF];
conservation=[dN;dF];
assert(all(conservation.MaxCO2Residual_mol<1e-7) && ...
       all(conservation.MaxTotalResidual_mol<1e-7) && ...
       all(conservation.MaxCpEnergyResidual_J<1e-3),...
       'At least one case failed the full-cycle conservation tolerances.');

fprintf('\nFLOW FAULT RESULTS (nominal followed by fault)\n');
disp(caseSummary(:,{'Case','Flow_SLPM','AdsCO2In_mol',...
    'AdsNetCO2Retained_mol','AdsRemoval_percent',...
    'CO2OutAt80_volpct','MeanPressureDrop30to75_Pa',...
    'LoadingAfterAds_mol_kg','LoadingRegenerated_mol_kg',...
    'HeatingEnergy_kJ'}));
fprintf('\nCONSERVATION CHECKS\n');
disp(conservation);
fprintf('All tests and conservation checks PASSED.\n');
fprintf('NOTE: total delivered CO2 also changes when inlet SLPM changes.\n');
fprintf('NOTE: 6 SLPM fault is a simulation, not measured fault validation.\n');

% Reconstruct pressure drop with the same Ergun inlet half-cell method
% used by steve_adsorption_trial (not a different pressure model).
tA=nominal.timeAds_s/60;
tD=80+nominal.timeDes_s/60;
dPN=adsorption_pressure_drop(nominal);
dPF=adsorption_pressure_drop(fault);

% Plot 1: adsorption breakthrough and mass-throughput metrics.
f1=figure('Name','STEVE airflow fault: CO2 breakthrough','Color','w');
subplot(2,2,1);hold on;
plot(tA,nominal.adsorption_yout_volpct,'LineWidth',1.7);
plot(tA,fault.adsorption_yout_volpct,'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
title('Adsorption outlet CO2');
legend({sprintf('Nominal %.3g SLPM',nominalSLPM),...
    sprintf('Fault %.3g SLPM',faultSLPM)},'Location','best');
subplot(2,2,2);hold on;
plot(tA,100*nominal.adsorption_yout_volpct/(100*pN.yCO2),'LineWidth',1.7);
plot(tA,100*fault.adsorption_yout_volpct/(100*pF.yCO2),'LineWidth',1.7);
yline(5,'--','5% of inlet');
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Outlet / inlet [%]');
title('Normalized CO2 breakthrough');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,3);hold on;
plot(tA,nominal.adsorption_states(:,5*N+1),'LineWidth',1.7);
plot(tA,fault.adsorption_states(:,5*N+1),'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Cumulative CO2 out [mol]');
title('CO2 passing through adsorption outlet');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,4);hold on;
plot(tA,pN.nDotIn*pN.yCO2*nominal.timeAds_s-...
    nominal.adsorption_states(:,5*N+1),'LineWidth',1.7);
plot(tA,pF.nDotIn*pF.yCO2*fault.timeAds_s-...
    fault.adsorption_states(:,5*N+1),'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Net inlet-minus-outlet CO2 [mol]');
title('Cumulative net CO2 retained in bed');
legend({'Nominal','Fault'},'Location','best');
saveas(f1,fullfile(outDir,'fault_adsorption_co2.png'));

% Plot 2: momentum and temperature.
f2=figure('Name','STEVE airflow fault: momentum and temperatures','Color','w');
subplot(2,2,1);hold on;
plot(tA,dPN,'LineWidth',1.7);
plot(tA,dPF,'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Bed pressure drop [Pa]');
title('Ergun pressure drop');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,2);hold on;
plot(tA,mean(nominal.adsorption_states(:,3*N+1:4*N),2)-273.15,...
    'LineWidth',1.7);
plot(tA,mean(fault.adsorption_states(:,3*N+1:4*N),2)-273.15,...
    'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Mean bed temperature [C]');
title('Adsorption bed temperature');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,3);hold on;
plot(tD,mean(nominal.desorption_states(:,3*N+1:4*N),2)-273.15,...
    'LineWidth',1.7);
plot(tD,mean(fault.desorption_states(:,3*N+1:4*N),2)-273.15,...
    'LineWidth',1.7);
grid on;xlim([80 160]);
xlabel('Full-cycle time [min]');ylabel('Mean bed temperature [C]');
title('Desorption bed temperature');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,4);hold on;
plot(tD,nominal.heating_W,'LineWidth',1.7);
plot(tD,fault.heating_W,'LineWidth',1.7);
grid on;xlim([80 160]);
xlabel('Full-cycle time [min]');ylabel('Prescribed wall heating [W]');
title('Same 23 W maximum power controller');
legend({'Nominal','Fault'},'Location','best');
saveas(f2,fullfile(outDir,'fault_pressure_temperature.png'));

% Plot 3: sorbent loading and vacuum release.
f3=figure('Name','STEVE airflow fault: regeneration','Color','w');
subplot(2,2,1);hold on;
plot(tA,mean(nominal.adsorption_states(:,2*N+1:3*N),2),'LineWidth',1.7);
plot(tA,mean(fault.adsorption_states(:,2*N+1:3*N),2),'LineWidth',1.7);
grid on;xlim([0 80]);
xlabel('Adsorption time [min]');ylabel('Mean sorbent loading [mol/kg]');
title('Adsorption loading');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,2);hold on;
plot(tD,mean(nominal.desorption_states(:,2*N+1:3*N),2),'LineWidth',1.7);
plot(tD,mean(fault.desorption_states(:,2*N+1:3*N),2),'LineWidth',1.7);
grid on;xlim([80 160]);
xlabel('Full-cycle time [min]');ylabel('Mean sorbent loading [mol/kg]');
title('Regeneration loading');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,3);hold on;
plot(tD,nominal.desorption_states(:,5*N+1),'LineWidth',1.7);
plot(tD,fault.desorption_states(:,5*N+1),'LineWidth',1.7);
grid on;xlim([80 160]);
xlabel('Full-cycle time [min]');ylabel('Cumulative vacuum CO2 [mol]');
title('Continuous CO2 vacuum exhaust');
legend({'Nominal','Fault'},'Location','best');
subplot(2,2,4);hold on;
plot(tD,nominal.desorption_states(:,5*N+6)/1000,'LineWidth',1.7);
plot(tD,fault.desorption_states(:,5*N+6)/1000,'LineWidth',1.7);
grid on;xlim([80 160]);
xlabel('Full-cycle time [min]');ylabel('Prescribed heating energy [kJ]');
title('Cumulative wall heating');
legend({'Nominal','Fault'},'Location','best');
saveas(f3,fullfile(outDir,'fault_regeneration.png'));

% Plot 4: conservation residuals in both phases.
f4=figure('Name','STEVE airflow fault: conservation','Color','w');
fields={'CO2_residual_ads_mol','total_residual_ads_mol',...
    'Cp_energy_residual_ads_J'};
fieldsD={'CO2_residual_des_mol','total_residual_des_mol',...
    'Cp_energy_residual_des_J'};
labels={'CO2 residual [mol]','Total-molar residual [mol]',...
    'Cp-based energy residual [J]'};
for j=1:3
    subplot(3,1,j);hold on;
    plot(tA,nominal.(fields{j}),'LineWidth',1);
    plot(tD,nominal.(fieldsD{j}),'LineWidth',1);
    plot(tA,fault.(fields{j}),'--','LineWidth',1);
    plot(tD,fault.(fieldsD{j}),'--','LineWidth',1);
    xline(80,':');grid on;xlim([0 160]);
    xlabel('Full-cycle time [min]');ylabel(labels{j});
    if j==1
        title('Includes instantaneous vent and vacuum exhaust');
        legend({'Nominal ads','Nominal des','Fault ads','Fault des'},...
            'Location','best');
    end
end
saveas(f4,fullfile(outDir,'fault_conservation.png'));

% CSV results for manuscript and plot regeneration.
writetable(caseSummary,fullfile(outDir,'fault_summary.csv'));
writetable(conservation,fullfile(outDir,'fault_conservation.csv'));
adsorptionTimeSeries=table(tA,nominal.adsorption_yout_volpct,...
    fault.adsorption_yout_volpct,dPN,dPF,...
    mean(nominal.adsorption_states(:,2*N+1:3*N),2),...
    mean(fault.adsorption_states(:,2*N+1:3*N),2),...
    'VariableNames',{'AdsorptionTime_min','NominalCO2out_volpct',...
    'FaultCO2out_volpct','Nominal_dP_Pa','Fault_dP_Pa',...
    'NominalLoading_mol_kg','FaultLoading_mol_kg'});
writetable(adsorptionTimeSeries,fullfile(outDir,'fault_adsorption_timeseries.csv'));
desorptionTimeSeries=table(tD,nominal.desorption_exhaust_mol_s,...
    fault.desorption_exhaust_mol_s,nominal.heating_W,fault.heating_W,...
    mean(nominal.desorption_states(:,2*N+1:3*N),2),...
    mean(fault.desorption_states(:,2*N+1:3*N),2),...
    'VariableNames',{'CycleTime_min','NominalVacuumExhaust_mol_s',...
    'FaultVacuumExhaust_mol_s','NominalHeat_W','FaultHeat_W',...
    'NominalLoading_mol_kg','FaultLoading_mol_kg'});
writetable(desorptionTimeSeries,fullfile(outDir,'fault_desorption_timeseries.csv'));

study=struct('N',N,'nominalFlow_SLPM',nominalSLPM,...
    'faultFlow_SLPM',faultSLPM,'nominal',nominal,'fault',fault,...
    'caseSummary',caseSummary,'conservation',conservation,...
    'adsorptionTimeSeries',adsorptionTimeSeries,...
    'desorptionTimeSeries',desorptionTimeSeries,...
    'output_folder',outDir);
save(fullfile(outDir,'reduced_airflow_study.mat'),'study','-v7.3');
fprintf('Saved four comparisons, CSV tables and MAT report to:\n%s\n',outDir);
end

function [s,c] = summarize_case(r,caseLabel)
p=r.parameters; N=p.N; base=5*N+2;
X=r.adsorption_states; D=r.desorption_states;
tAds=r.timeAds_s(:)/60;
P=X(:,1:N)*p.Pscale;
y=X(:,N+1:2*N);
T=X(:,3*N+1:4*N);
q=X(:,2*N+1:3*N);
qd=D(:,2*N+1:3*N);
ng=p.VgasCell.*P./(p.R.*T);
nGasCO2=sum(ng.*y,2);
nin=p.nDotIn*p.yCO2*p.tAds;
nout=X(end,base-1);
netRetained=nin-nout;
solidUptake=p.mSorbent*(mean(q(end,:))-mean(q(1,:)));
gasUptake=nGasCO2(end)-nGasCO2(1);
assert(abs(netRetained-solidUptake-gasUptake)<1e-7,...
    'Adsorption CO2 inlet/outlet vs gas+solid inventory inconsistent.');
assert(nin>0 && netRetained>=-1e-7,...
    'Nonphysical cumulative adsorption CO2 uptake.');
dP=adsorption_pressure_drop(r);
mid=tAds>=30 & tAds<=75;
qAds=mean(q(end,:)); qDes=mean(qd(end,:));
regen=qAds-qDes;
maxCO2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
maxTot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
maxCp=max(abs([r.Cp_energy_residual_ads_J(:);...
    r.Cp_energy_residual_des_J(:)]));
s=table({caseLabel},p.Qstd*60000,100*p.yCO2,...
    nin,nout,netRetained,100*netRetained/nin,solidUptake,...
    r.adsorption_yout_volpct(end),...
    steve_late_breakthrough(tAds,r.adsorption_yout_volpct,100*p.yCO2,0.05),...
    steve_late_breakthrough(tAds,r.adsorption_yout_volpct,100*p.yCO2,0.10),...
    mean(dP(mid)),dP(end),...
    qAds,qDes,regen,100*regen/qAds,...
    D(end,base-1),r.vacuum_vent.CO2_mol,...
    D(end,base+4)/1000,...
    'VariableNames',{'Case','Flow_SLPM','InletCO2_volpct',...
    'AdsCO2In_mol','AdsCO2Out_mol','AdsNetCO2Retained_mol',...
    'AdsRemoval_percent','SolidCO2Uptake_mol','CO2OutAt80_volpct',...
    't5pctBreakthrough_min','t10pctBreakthrough_min',...
    'MeanPressureDrop30to75_Pa','PressureDropAt80_Pa',...
    'LoadingAfterAds_mol_kg','LoadingAfterDes_mol_kg',...
    'LoadingRegenerated_mol_kg','RegeneratedFraction_percent',...
    'ContinuousVacCO2_mol','InstantVentCO2_mol','HeatingEnergy_kJ'});
c=table({caseLabel},maxCO2,maxTot,maxCp,...
    'VariableNames',{'Case','MaxCO2Residual_mol',...
    'MaxTotalResidual_mol','MaxCpEnergyResidual_J'});
end

function dp = adsorption_pressure_drop(r)
p=r.parameters; N=p.N;
P=r.adsorption_states(:,1:N)*p.Pscale;
T=r.adsorption_states(:,3*N+1:4*N);
dp=zeros(size(P,1),1);
for i=1:size(P,1)
    mu=steve_gas_viscosity(T(i,1),p);
    a=p.Kvisc*mu/p.A;
    b=p.Kinert*p.MWgas/(p.A^2);
    K=p.R*T(i,1)*(a*p.nDotIn+b*p.nDotIn^2);
    Pin=sqrt(P(i,1)^2+K*p.dz);
    dp(i)=Pin-p.Pout_ads;
end
end

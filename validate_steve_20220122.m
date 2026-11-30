function holdout = validate_steve_20220122(studyOrResults, referenceCSV)
% VALIDATE_STEVE_20220122 Independent-day thermal validation, NO refitting.
%
%   holdout = validate_steve_20220122(study);
%   holdout = validate_steve_20220122(study.trial23);
%   holdout = validate_steve_20220122;
%
% Uses 20220122.csv hot-bed adsorption/desorption cycles 2--7 as a held-out
% experimental dataset. Uses precomputed +/-15 s median samples; see
% extract_20220122_reference.py for exact extraction and source channels.
% The provided model trajectory is from the original 20220120 cycle-3 model
% setup. No kinetics, thermal properties, hydraulic resistance, effective
% heating power, initial states, or measured inlet conditions are refit.
%
% IMPORTANT: comparing unchanged operating conditions is an OUT-OF-SAMPLE
% REPRODUCIBILITY TEST, not a condition-matched experimental simulation.
% It uses the model conditions determined from 20220120. The 20220122
% gas-flow, inlet CO2 and starting temperatures are reported separately.
% Experimental downstream desorption CO2 / pressure are NOT confirmed to
% measure the vacuum exhaust port and are not scored as such.
%
% Existing full-cycle CO2, total molar and Cp-energy accounting is retained
% and checked; comparing a stored run does NOT recalculate its conservation.

folder = fileparts(mfilename('fullpath'));
if nargin<2 || isempty(referenceCSV)
    referenceCSV=fullfile(folder,'STEVE_20220122_cycles2to7_1min.csv');
end
assert(isfile(referenceCSV),'Missing reference CSV: %s',referenceCSV);
ref=readtable(referenceCSV);
requiredCols={'cycle','time_min','TC2_C','TC3_C','TC4_C',...
    'CO2_upstream_volpct','CO2_downstream_volpct','flow_upstream_SLPM',...
    'bed_dP_Pa','vacuum_pump_command','heater_duty_pct'};
for k=1:numel(requiredCols)
    assert(ismember(requiredCols{k},ref.Properties.VariableNames), ...
        'Missing reference column: %s',requiredCols{k});
end
cycles=(2:7)';
for c=cycles'
    rc=ref(ref.cycle==c,:);
    assert(height(rc)==161 && all(rc.time_min(:)==(0:160)'),...
        'Cycle %d must have a minute 0 through 160 reference.',c);
end

if nargin<1 || isempty(studyOrResults)
    % Reuse the existing saved 23 W case, without rerunning the model.
    modelFolder=folder;
    f23=fullfile(modelFolder,'results_full_cycle_23p000W_N180',...
        'integrated_full_cycle_results.mat');
    f35=fullfile(modelFolder,'results_full_cycle_35p000W_N180',...
        'integrated_full_cycle_results.mat');
    if ~isfile(f23)
        error(['Cannot find saved 23 W result: %s\n',...
            'Pass the existing study variable instead: ',...
            'holdout = validate_steve_20220122(study);'],f23);
    end
    s23=load(f23,'results');r23=s23.results;
    if isfile(f35)
        s35=load(f35,'results');r35=s35.results;
    else
        r35=[];
    end
elseif isstruct(studyOrResults) && isfield(studyOrResults,'trial23')
    r23=studyOrResults.trial23;
    if isfield(studyOrResults,'baseline35')
        r35=studyOrResults.baseline35;
    else
        r35=[];
    end
elseif isstruct(studyOrResults) && isfield(studyOrResults,'timeDes_s')
    r23=studyOrResults;r35=[];
else
    error('Pass the existing study structure or a single 23 W full-cycle result.');
end

models={r23};powers=23;
if ~isempty(r35)
    models{end+1}=r35; %#ok<AGROW>
    powers(end+1)=35; %#ok<AGROW>
end
assert(abs(r23.parameters.Qregen_total_W-23)<1e-8,...
    'The supplied 23 W model does not have Qregen_total_W=23. No refit allowed.');
if ~isempty(r35)
    assert(abs(r35.parameters.Qregen_total_W-35)<1e-8,...
        'The supplied 35 W model does not have Qregen_total_W=35.');
end

% Numerical safety checks are from the UNCHANGED existing model solutions.
% This is not a new simulation or an independent first-law energy test.
conservationRows=cell(numel(models),5);
curves=cell(numel(models),1);
for m=1:numel(models)
    r=models{m};n=numel(r.z_m);p=r.parameters;
    requiredFields={'timeAds_s','timeDes_s','adsorption_states',...
        'desorption_states','adsorption_yout_volpct','CO2_residual_ads_mol',...
        'CO2_residual_des_mol','total_residual_ads_mol',...
        'total_residual_des_mol','Cp_energy_residual_ads_J',...
        'Cp_energy_residual_des_J','heating_W'};
    for k=1:numel(requiredFields)
        assert(isfield(r,requiredFields{k}),...
            'Simulation %d missing field %s',m,requiredFields{k});
    end
    assert(size(r.adsorption_states,2)>=5*n && ...
        size(r.desorption_states,2)>=5*n,'Model state size mismatch');
    maxCO2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
    maxTot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
    maxE=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
    assert(maxCO2<1e-7 && maxTot<1e-7 && maxE<1e-3,...
        'Existing %g W simulation violates conservation guardrails.',powers(m));
    conservationRows(m,:)={powers(m),maxCO2,maxTot,maxE,n};
    tAds=r.timeAds_s(:)/60;
    tDes=r.parameters.tAds/60 + r.timeDes_s(:)/60;
    z=r.z_m(:);
    if isfield(p,'zTC'),zTC=p.zTC(:);else,zTC=[.1651;.254;.3429];end
    assert(numel(zTC)==3,'Expected 3 wall TC positions');
    tempAds=r.adsorption_states(:,4*n+(1:n))-273.15;
    tempDes=r.desorption_states(:,4*n+(1:n))-273.15;
    TAdsTC=interp1(z,tempAds.',zTC,'linear','extrap').';
    TDesTC=interp1(z,tempDes.',zTC,'linear','extrap').';

    % Model packed-bed pressure drop, consistent with the earlier grid study.
    % The inlet face P is recovered from the first cell and half-cell Ergun.
    dp=zeros(numel(tAds),1);
    for k=1:numel(tAds)
        state=r.adsorption_states(k,:);
        Pfirst=state(1)*p.Pscale;
        Tfirst=state(3*n+1);
        mu=steve_gas_viscosity(Tfirst,p);
        a=p.Kvisc*mu/p.A;
        b=p.Kinert*p.MWgas/p.A^2;
        K=p.R*Tfirst*(a*p.nDotIn+b*p.nDotIn^2);
        Pin=sqrt(Pfirst^2+K*p.dz);
        dp(k)=Pin-p.Pout_ads;
    end
    curves{m}=struct('tAds',tAds,'tDes',tDes,'tempAdsTC',TAdsTC,...
        'tempDesTC',TDesTC,'co2Out',r.adsorption_yout_volpct(:),...
        'dP',dp,'heat_W',r.heating_W(:),...
        'CO2_ads_residual',r.CO2_residual_ads_mol(:),...
        'CO2_des_residual',r.CO2_residual_des_mol(:),...
        'total_ads_residual',r.total_residual_ads_mol(:),...
        'total_des_residual',r.total_residual_des_mol(:),...
        'Cp_ads_residual',r.Cp_energy_residual_ads_J(:),...
        'Cp_des_residual',r.Cp_energy_residual_des_J(:));
end
conservation=cell2table(conservationRows,'VariableNames',...
    {'Power_W','MaxCO2Residual_mol','MaxTotalResidual_mol',...
     'MaxCpEnergyResidual_J','N'});

if numel(curves)==2
    % Power overrides affect desorption only. No stealth modifications.
    ta=curves{1}.tAds;
    y0=curves{1}.co2Out;
    y1=interp1(curves{2}.tAds,curves{2}.co2Out,ta,'linear');
    assert(max(abs(y0-y1))<1e-8,...
        'Unexpected adsorption difference between stored 23 and 35 W runs.');
end

TCnames={'TC2','TC3','TC4'};
windows={'Ramp80to120','Hold120to160','Desorption80to160'};
limits=[80 120;120 160;80 160];
thermRows=cell(numel(cycles)*numel(models)*3*3,9);ntherm=0;
timingRows=cell(numel(cycles)*numel(models)*3*2,7);ntiming=0;
adsRows=cell(numel(cycles)*numel(models),10);nads=0;
conditionRows=cell(numel(cycles),9);
for ci=1:numel(cycles)
    cyc=cycles(ci);rc=ref(ref.cycle==cyc,:);
    tRef=rc.time_min(:);
    mTC=[rc.TC2_C,rc.TC3_C,rc.TC4_C];
    wAds=tRef>=20&tRef<=75;
    wDes=tRef>=90&tRef<=150;
    conditionRows(ci,:)={cyc,...
        median(rc.flow_upstream_SLPM(wAds),'omitnan'),...
        median(rc.CO2_upstream_volpct(wAds),'omitnan'),...
        median(rc.bed_dP_Pa(wAds),'omitnan'),...
        median(rc.vacuum_pump_command(wDes),'omitnan'),...
        mTC(1,1),mTC(1,2),mTC(1,3),...
        median(rc.heater_duty_pct(wDes),'omitnan')};
    for m=1:numel(models)
        c=curves{m};
        mAdsCO2=interp1(tRef,rc.CO2_downstream_volpct(:),c.tAds,'linear',NaN);
        mAdsDP=interp1(tRef,rc.bed_dP_Pa(:),c.tAds,'linear',NaN);
        useCO2=(c.tAds>=10 & c.tAds<=75 & isfinite(mAdsCO2));
        useLate=(c.tAds>=55 & c.tAds<=80 & isfinite(mAdsCO2));
        useDP=(c.tAds>=30 & c.tAds<=75 & isfinite(mAdsDP));
        assert(nnz(useCO2)>20 && nnz(useLate)>20 && nnz(useDP)>20);
        eCO2=c.co2Out-mAdsCO2;
        eDP=c.dP-mAdsDP;
        nads=nads+1;
        adsRows(nads,:)={cyc,powers(m),...
            sqrt(mean(eCO2(useCO2).^2)),...
            sqrt(mean(eCO2(useLate).^2)),...
            sqrt(mean(eDP(useDP).^2)),...
            c.co2Out(end),mAdsCO2(end),...
            median(rc.CO2_upstream_volpct(wAds),'omitnan'),...
            median(rc.flow_upstream_SLPM(wAds),'omitnan'),...
            median(rc.bed_dP_Pa(wAds),'omitnan')};
        mDesTC=interp1(tRef,mTC,c.tDes,'linear',NaN);
        for tc=1:3
            e=c.tempDesTC(:,tc)-mDesTC(:,tc);
            for w=1:numel(windows)
                mask=(c.tDes>=limits(w,1) & c.tDes<=limits(w,2))&isfinite(e);
                assert(nnz(mask)>20,'Too few validation points');
                ntherm=ntherm+1;
                thermRows(ntherm,:)={cyc,powers(m),TCnames{tc},windows{w},...
                    sqrt(mean(e(mask).^2)),mean(e(mask)),...
                    mean(abs(e(mask))),max(abs(e(mask))),nnz(mask)};
            end
            for threshold=[150 190]
                measuredT=first_cross(tRef(tRef>=80),mTC(tRef>=80,tc),threshold);
                modeledT=first_cross(c.tDes,c.tempDesTC(:,tc),threshold);
                ntiming=ntiming+1;
                timingRows(ntiming,:)={cyc,powers(m),TCnames{tc},threshold,...
                    measuredT,modeledT,modeledT-measuredT};
            end
        end
    end
end
thermalMetrics=cell2table(thermRows(1:ntherm,:),'VariableNames',...
    {'Cycle','Power_W','Thermocouple','Window','RMSE_C','Bias_C',...
    'MAE_C','MaxAbsError_C','NSamples'});
heatingTiming=cell2table(timingRows(1:ntiming,:),'VariableNames',...
    {'Cycle','Power_W','Thermocouple','Threshold_C',...
    'Measured_min','Model_min','ModelMinusMeasured_min'});
adsorptionMetrics=cell2table(adsRows(1:nads,:),'VariableNames',...
    {'Cycle','Power_W','CO2_RMSE_10to75_volpct',...
    'CO2_RMSE_55to80_volpct','dP_RMSE_30to75_Pa',...
    'ModelCO2_at80_volpct','MeasuredCO2_at80_volpct',...
    'MedianInletCO2_volpct','MedianInletFlow_SLPM','MedianBedDP_Pa'});
conditions=cell2table(conditionRows,'VariableNames',...
    {'Cycle','MedianInletFlow_SLPM','MedianInletCO2_volpct',...
    'MedianBedDP_Pa','MedianVacuumPumpCommand',...
    'InitialTC2_C','InitialTC3_C','InitialTC4_C','MedianHeaterDuty_pct'});

summaryRows=cell(numel(models)*3,5);s=0;
for m=1:numel(models)
    for tc=1:3
        use=thermalMetrics.Power_W==powers(m) & ...
            strcmp(thermalMetrics.Thermocouple,TCnames{tc}) &...
            strcmp(thermalMetrics.Window,'Desorption80to160');
        ramp=thermalMetrics.Power_W==powers(m)&...
            strcmp(thermalMetrics.Thermocouple,TCnames{tc}) &...
            strcmp(thermalMetrics.Window,'Ramp80to120');
        useTime=heatingTiming.Power_W==powers(m)&...
            strcmp(heatingTiming.Thermocouple,TCnames{tc})&...
            heatingTiming.Threshold_C==150;
        s=s+1;
        summaryRows(s,:)={powers(m),TCnames{tc},...
            mean(thermalMetrics.RMSE_C(use)),...
            mean(thermalMetrics.RMSE_C(ramp)),...
            mean(heatingTiming.ModelMinusMeasured_min(useTime))};
    end
end
summary=cell2table(summaryRows,'VariableNames',...
    {'Power_W','Thermocouple','MeanFullDesRMSE_C',...
    'MeanRampRMSE_C','Mean150CtimingError_min'});

outDir=fullfile(folder,sprintf('results_20220122_holdout_N%d',...
    numel(r23.z_m)));
if ~exist(outDir,'dir'),mkdir(outDir);end
writetable(thermalMetrics,fullfile(outDir,'thermal_metrics_20220122.csv'));
writetable(heatingTiming,fullfile(outDir,'threshold_timing_20220122.csv'));
writetable(adsorptionMetrics,fullfile(outDir,'adsorption_diagnostics_20220122.csv'));
writetable(conditions,fullfile(outDir,'experimental_conditions_20220122.csv'));
writetable(summary,fullfile(outDir,'thermal_holdout_summary_20220122.csv'));
writetable(conservation,fullfile(outDir,'original_model_conservation_checks.csv'));

fprintf('\nSTEVE HELD-OUT JANUARY 22, 2022 VALIDATION\n');
fprintf('--------------------------------------------------------------\n');
fprintf('Unchanged 20220120 model, powers tested: %s W, N=%d\n',...
    mat2str(powers),numel(r23.z_m));
fprintf('20220122.csv hot-bed cycles: 2--7; cycle 1 excluded (cold start).\n');
fprintf('NO parameters or initial conditions refitted to held-out data.\n');
fprintf('\nEXPERIMENTAL OPERATING CONDITIONS\n');
disp(conditions);
fprintf('\nMEAN THERMAL VALIDATION ACROSS CYCLES (lower RMSE better)\n');
disp(summary);
fprintf('\nMODEL CONSERVATION: original saved model trajectories\n');
disp(conservation);
fprintf('\nADSORPTION DIAGNOSTICS ACROSS CYCLES\n');
disp(adsorptionMetrics);
fprintf('\nCaveats: same operating protocol; trial 23 W is effective wall heat, not measured watts.\n');
fprintf('The thermocouple locations, gas-flow boundaries, and initial conditions still\n');
fprintf('reflect the 20220120-calibrated model. Not vacuum-port validation.\n');

% Figure 1: January 22 independent cycle 3 wall temperatures.
rc=ref(ref.cycle==3,:); refT=rc.time_min(:);
meas=[rc.TC2_C,rc.TC3_C,rc.TC4_C];
f1=figure('Color','w','Name','Jan 22 held-out full-cycle TC validation',...
    'Position',[80 80 1050 870]);
for tc=1:3
    subplot(3,1,tc);hold on;
    plot(refT,meas(:,tc),'Color',[0.47 0.47 0.47],...
        'LineWidth',1.3,'DisplayName','20220122 cycle 3 measured');
    plot(curves{1}.tDes,curves{1}.tempDesTC(:,tc),...
        'Color',[0.09 0.47 0.75],'LineWidth',1.7,...
        'DisplayName','23 W (from 20220120)');
    plot(curves{1}.tAds,curves{1}.tempAdsTC(:,tc),...
        'Color',[0.09 0.47 0.75],'LineWidth',1.7,'HandleVisibility','off');
    if numel(curves)>1
        plot(curves{2}.tDes,curves{2}.tempDesTC(:,tc),...
            'Color',[0.88 0.38 0.15],'LineWidth',1.4,...
            'DisplayName','35 W reference');
    end
    xline(80,'--k','Switch');grid on;xlim([0 160]);
    xlabel('Time since adsorption start [min]');ylabel('Wall T [C]');
    title(sprintf('TC%d: independent 20220122 validation',tc+1));
    legend('Location','best');
end
saveas(f1,fullfile(outDir,'01_heldout_cycle3_wall_temperature.png'));

% Figure 2: RMSE across ALL held-out hot-bed cycles.
f2=figure('Color','w','Name','Jan 22 six-cycle thermal RMSE',...
    'Position',[100 100 1060 750]);
for tc=1:3
    subplot(3,1,tc);hold on;
    rmse=zeros(numel(cycles),numel(models));
    for m=1:numel(models)
        for ci=1:numel(cycles)
            ix=thermalMetrics.Cycle==cycles(ci)&...
                thermalMetrics.Power_W==powers(m)&...
                strcmp(thermalMetrics.Thermocouple,TCnames{tc})&...
                strcmp(thermalMetrics.Window,'Desorption80to160');
            assert(nnz(ix)==1);rmse(ci,m)=thermalMetrics.RMSE_C(ix);
        end
    end
    bar(cycles,rmse,'grouped');grid on;
    ylabel('RMSE [C]');xlabel('Held-out Jan 22 cycle');
    title(sprintf('%s: desorption 80--160 min',TCnames{tc}));
    if numel(models)>1,legend('23 W','35 W','Location','best');end
end
saveas(f2,fullfile(outDir,'02_heldout_six_cycle_rmse.png'));

% Figure 3: adsorption and pressure diagnostic for independent cycle 3.
f3=figure('Color','w','Name','Jan 22 adsorption diagnostic',...
    'Position',[120 120 1050 650]);
subplot(2,1,1);hold on;
plot(refT,rc.CO2_downstream_volpct,'Color',[.5 .5 .5],...
    'LineWidth',1.3,'DisplayName','Measured downstream CO2');
plot(curves{1}.tAds,curves{1}.co2Out,'LineWidth',1.5,...
    'DisplayName','Model (same adsorption for 23/35 W)');
xlim([0 80]);ylim([0 0.35]);grid on;
xlabel('Adsorption time [min]');ylabel('CO2 [vol%]');
title('Independent dataset: CO2 mismatch retained, not refitted');
legend('Location','best');
subplot(2,1,2);hold on;
plot(refT,rc.bed_dP_Pa,'Color',[.5 .5 .5],...
    'LineWidth',1.2,'DisplayName','Measured bed dP');
plot(curves{1}.tAds,curves{1}.dP,'LineWidth',1.5,...
    'DisplayName','Model (original calibrated resistance)');
xlim([0 80]);grid on;xlabel('Adsorption time [min]');
ylabel('Differential pressure [Pa]');legend('Location','best');
saveas(f3,fullfile(outDir,'03_heldout_adsorption_CO2_pressure.png'));

holdout=struct('thermalMetrics',thermalMetrics,'heatingTiming',heatingTiming,...
    'adsorptionMetrics',adsorptionMetrics,'conditions',conditions,...
    'summary',summary,'conservation',conservation,'reference_file',referenceCSV,...
    'cycles',cycles,'output_folder',outDir,'model_powers',powers,...
    'model_initial_conditions_refit',false,...
    'vacuum_pressure_validated',false,'vacuum_CO2_validated',false);
save(fullfile(outDir,'heldout_20220122_validation.mat'),'holdout');
fprintf('Saved holdout plots, CSV tables, and MAT report to:\n%s\n',outDir);
end

function tCross=first_cross(t,y,threshold)
% First upward crossing of threshold with linear interpolation.
t=t(:);y=y(:);valid=isfinite(t)&isfinite(y);t=t(valid);y=y(valid);
tCross=NaN;
if numel(t)<2,return;end
ix=find(y(1:end-1)<threshold & y(2:end)>=threshold,1,'first');
if isempty(ix),return;end
if y(ix+1)==y(ix),tCross=t(ix+1);return;end
tCross=t(ix)+(threshold-y(ix))*(t(ix+1)-t(ix))/(y(ix+1)-y(ix));
end

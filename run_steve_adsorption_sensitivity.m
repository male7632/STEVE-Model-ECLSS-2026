function study = run_steve_adsorption_sensitivity(N)
% RUN_STEVE_ADSORPTION_SENSITIVITY  Calibrate on 20220120, NOT 20220122.
%
%   study = run_steve_adsorption_sensitivity(180);
%
% One-at-a-time sweeps isolate Langmuir qMax from kinetic kLDF.
% A single combined trial tests the one-at-a-time winners together.
% Selection is based ONLY on 20220120 cycle 3 outlet CO2 (20-80 min),
% NOT on held-out 20220122. See validate_steve_adsorption_holdout.
%
% We intentionally exclude the first 20 min from the FIT due to the
% recurrent downstream startup spike/sensor transit uncertainty. It is
% still displayed. Late breakthrough is weighted more heavily:
% score = sqrt(0.4*RMSE(20-75)^2 + 0.6*RMSE(55-80)^2).
% q0, inlet, bed pressure, mass, heat transfer, Ergun hydraulic diameter,
% and the 23 W DESORPTION prescription stay fixed throughout.

if nargin<1 || isempty(N),N=180;end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
root=fileparts(mfilename('fullpath'));
ref=readtable(fullfile(root,'STEVE_cycle3_full_reference_1min.csv'));
required={'time_min','CO2_downstream_volpct','bed_dP_Pa',...
    'TC2_C','TC3_C','TC4_C'};
for j=1:numel(required)
    assert(ismember(required{j},ref.Properties.VariableNames),...
        'Calibration reference is missing %s',required{j});
end
fprintf('\nSTEVE ADSORPTION BREAKTHROUGH: qMax vs kLDF\n');
fprintf('--------------------------------------------------\n');
fprintf('N=%d; fit ONLY 20220120 cycle 3; 20220122 reserved.\n',N);
fprintf('23 W heater, effective d=1.184 mm, thermal parameters FIXED.\n');
test_steve_energy_rhs;
test_steve_energy_budget_identity;

p0=steve_parameters();
qNominal=p0.qMax;
kNominal=0.020;
qFactors=[0.80,1.00,1.20,1.40,1.60];
kFactors=[0.25,0.50,1.00,2.00,4.00];

% The baseline is computed once and shared between both one-factor sweeps.
spec={}; group={}; names={};
for j=1:numel(qFactors)
    if abs(qFactors(j)-1)<1e-12
        group{end+1}='Baseline';names{end+1}='Nominal'; %#ok<AGROW>
    else
        group{end+1}='Capacity';names{end+1}=sprintf('qMax x %.2g',qFactors(j)); %#ok<AGROW>
    end
    spec{end+1}=struct('qMax',qNominal*qFactors(j),'kLDF',kNominal); %#ok<AGROW>
end
for j=1:numel(kFactors)
    if abs(kFactors(j)-1)<1e-12,continue;end
    group{end+1}='Kinetics';names{end+1}=sprintf('kLDF x %.2g',kFactors(j)); %#ok<AGROW>
    spec{end+1}=struct('qMax',qNominal,'kLDF',kNominal*kFactors(j)); %#ok<AGROW>
end

runs=cell(numel(spec)+1,1);
caseRows=cell(numel(spec)+1,14);
for i=1:numel(spec)
    fprintf('\n[%d/%d] %s  qMax=%.4g mol/kg; kLDF=%.4g 1/s\n',...
        i,numel(spec),names{i},spec{i}.qMax,spec{i}.kLDF);
    runs{i}=steve_adsorption_trial(N,spec{i});
    caseRows(i,:)=metrics(runs{i},ref,names{i},group{i});
    fprintf('  RMSE20-75=%.5f vol%%; RMSE55-80=%.5f vol%%; y80=%.5f vol%%\n',...
        caseRows{i,5},caseRows{i,6},caseRows{i,8});
end

% Optional reproducibility check against the already saved full-cycle
% nominal run (if present). This detects a discrepancy in the copy of the
% full-cycle initial conditions or its adsorption-only ODE setup.
fullFile=fullfile(root,sprintf('results_full_cycle_23p000W_N%d',N),...
    'integrated_full_cycle_results.mat');
if isfile(fullFile)
    saved=load(fullFile,'results');
    orig=saved.results;
    baseline=runs{2}; % qFactors(2) == 1
    if isequal(orig.timeAds_s(:),baseline.time_s(:))
        err=max(abs(orig.adsorption_yout_volpct(:)-...
            baseline.adsorption_yout_volpct(:)));
        assert(err<1e-5, 'Adsorption-only baseline differs from saved full-cycle!');
        fprintf('Original full-cycle adsorption cross-check passed (max delta %.3g vol%%).\n',err);
    else
        warning('Saved full-cycle output time grid differs; no baseline cross-check.');
    end
end

% Select individual best on the Jan 20 calibration objective only.
score=cell2mat(caseRows(1:numel(spec),7));
qSweep=1:numel(qFactors);
kSweep=[2,numel(qFactors)+(1:(numel(kFactors)-1))];
[~,qLocal]=min(score(qSweep));qBestIdx=qSweep(qLocal);
[~,kLocal]=min(score(kSweep));kBestIdx=kSweep(kLocal);

% The one-factor winners can interact: test their combined values exactly
% once without consulting held-out data.
qCandidate=runs{qBestIdx}.parameters.qMax;
kCandidate=runs{kBestIdx}.parameters.kLDF;
combinedIdx=[];
if qCandidate~=qNominal && kCandidate~=kNominal
    combinedIdx=numel(spec)+1;
    fprintf('\n[%d] Interaction check: qMax=%.4g, kLDF=%.4g\n',...
        combinedIdx,qCandidate,kCandidate);
    runs{combinedIdx}=steve_adsorption_trial(N,...
        struct('qMax',qCandidate,'kLDF',kCandidate));
    caseRows(combinedIdx,:)=metrics(runs{combinedIdx},ref,...
        'Combined one-factor winners','Combined');
    names{combinedIdx}='Combined one-factor winners';
    group{combinedIdx}='Combined';
else
    runs=runs(1:numel(spec));
    caseRows=caseRows(1:numel(spec),:);
end

caseTable=cell2table(caseRows,'VariableNames',{...
    'Case','Sweep','qMax_mol_kg','kLDF_per_s',...
    'RMSE_CO2_20to75_volpct','RMSE_CO2_55to80_volpct',...
    'CO2_weighted_score_volpct','PredictedCO2_at80_volpct',...
    'MeasuredCO2_at80_volpct','RMSE_dP_30to75_Pa',...
    'MeanTC_RMSE_20to75_C','MaxCO2Residual_mol',...
    'MaxTotalResidual_mol','MaxCpResidual_J'});
allScore=caseTable.CO2_weighted_score_volpct;
[~,chosenIdx]=min(allScore);
baselineIdx=2;
base=runs{baselineIdx};
chosen=runs{chosenIdx};

% These quantities must remain locked for every OAT case.
locked={'dParticle','Pout_ads','nDotIn','Qregen_total_W',...
    'mSorbent','epsilon','h_int','k_eff','Cp_z','Cp_g',...
    'includeHeatOfAdsorption','includeDesorptionHeat'};
for i=1:numel(runs)
    for j=1:numel(locked)
        field=locked{j};
        assert(isequal(runs{i}.parameters.(field),base.parameters.(field)),...
            'Unexpected change in supposedly locked field: %s',field);
    end
end

out=fullfile(root,sprintf('results_adsorption_sensitivity_N%d',N));
if ~exist(out,'dir'),mkdir(out);end
writetable(caseTable,fullfile(out,'20220120_calibration_sweep.csv'));

fprintf('\n20220120 CALIBRATION RESULTS (lower CO2 score better)\n');
disp(caseTable(:,1:11));
fprintf('\nJAN 20 ONLY: selected case %d (%s): qMax=%.4g, kLDF=%.4g\n',...
    chosenIdx,caseTable.Case{chosenIdx},...
    chosen.parameters.qMax,chosen.parameters.kLDF);
fprintf('Nominal CO2 score %.5g, selected %.5g vol%%.\n',...
    allScore(baselineIdx),allScore(chosenIdx));
fprintf('All cases passed adsorption CO2, total-molar and Cp-energy checks.\n');
fprintf('No January 22 measurements were used in calibration/selection.\n');

% Figure 1: one-factor outlet responses vs Jan 20, both full and late zoom.
fig=figure('Color','w','Name','STEVE qMax and kLDF adsorption sweeps',...
    'Position',[75 75 1180 830]);
refT=ref.time_min(:);refCO2=ref.CO2_downstream_volpct(:);
for side=1:2
    if side==1,ix=qSweep;ttl='Capacity sweep (kLDF fixed)';
    else,ix=kSweep;ttl='Kinetics sweep (qMax fixed)';end
    for zoom=1:2
        subplot(2,2,(side-1)*2+zoom);hold on;
        plot(refT,refCO2,'Color',[.35 .35 .35],'LineWidth',1.7,...
            'DisplayName','20220120 measured');
        for j=ix
            r=runs{j};
            plot(r.time_min,r.adsorption_yout_volpct,'LineWidth',1.2,...
                'DisplayName',sprintf('q=%.3g, k=%.3g',...
                r.parameters.qMax,r.parameters.kLDF));
        end
        if zoom==1
            xlim([0 80]);ylim([0 .35]);
        else
            xlim([40 80]);ylim([0 .16]);
        end
        grid on;xlabel('Time since adsorption start [min]');
        ylabel('Downstream CO2 [vol%]');
        title(sprintf('%s: %s',ttl,ternary(zoom==1,'full','late zoom')));
        if zoom==1,legend('Location','best','FontSize',7);end
    end
end
saveas(fig,fullfile(out,'01_separate_capacity_kinetics_sweeps.png'));

% Figure 2: baseline vs chosen; temperature and pressure cross-checks.
fig2=figure('Color','w','Name','STEVE selected candidate vs baseline',...
    'Position',[85 85 1100 800]);
subplot(2,2,1);hold on;
plot(refT,refCO2,'Color',[.4 .4 .4],'LineWidth',1.5);
plot(base.time_min,base.adsorption_yout_volpct,'LineWidth',1.5);
plot(chosen.time_min,chosen.adsorption_yout_volpct,'LineWidth',1.5);
legend('Jan 20 sensor','Nominal','Jan 20 selected','Location','best');
xlim([0 80]);ylim([0 .35]);grid on;
ylabel('CO2 [vol%]');xlabel('Adsorption [min]');title('Outlet CO2');
subplot(2,2,2);hold on;
plot(refT,refCO2,'Color',[.4 .4 .4],'LineWidth',1.5);
plot(base.time_min,base.adsorption_yout_volpct,'LineWidth',1.5);
plot(chosen.time_min,chosen.adsorption_yout_volpct,'LineWidth',1.5);
xlim([45 80]);ylim([0 .16]);grid on;
ylabel('CO2 [vol%]');xlabel('Adsorption [min]');title('Late breakthrough');
subplot(2,2,3);hold on;
plot(refT,ref.bed_dP_Pa,'Color',[.4 .4 .4],'LineWidth',1.3);
plot(base.time_min,base.pressure_drop_Pa,'LineWidth',1.5);
plot(chosen.time_min,chosen.pressure_drop_Pa,'LineWidth',1.5);
xlim([10 80]);grid on;ylabel('dP [Pa]');xlabel('Adsorption [min]');
title('Check: hydraulic resistance stays fixed');
subplot(2,2,4);hold on;
plot(refT,ref.TC2_C,'Color',[.4 .4 .4],'LineWidth',1.3);
plot(base.time_min,base.wall_TC_C(:,1),'LineWidth',1.5);
plot(chosen.time_min,chosen.wall_TC_C(:,1),'LineWidth',1.5);
xlim([0 80]);grid on;ylabel('TC2 wall T [C]');xlabel('Adsorption [min]');
title('Check: thermal response remains plausible');
saveas(fig2,fullfile(out,'02_selected_vs_nominal_CO2_pressure_TC.png'));

% Figure 3: numerical conservation for selected and nominal.
fig3=figure('Color','w','Name','STEVE adsorption conservation trials',...
    'Position',[95 95 1020 790]);
fields={'CO2_residual_ads_mol','total_residual_ads_mol',...
        'Cp_energy_residual_ads_J'};
ylabelNames={'CO2 residual [mol]','Total-molar residual [mol]',...
             'Cp-energy residual [J]'};
for j=1:3
    subplot(3,1,j);hold on;
    plot(base.time_min,base.(fields{j}),'LineWidth',1.3);
    plot(chosen.time_min,chosen.(fields{j}),'LineWidth',1.3);
    grid on;xlim([0 80]);xlabel('Adsorption [min]');ylabel(ylabelNames{j});
    legend({'Nominal','Selected'},'Location','best');
end
saveas(fig3,fullfile(out,'03_adsorption_conservation.png'));

study=struct('N',N,'runs',{runs},'caseTable',caseTable,...
    'baselineIndex',baselineIdx,'chosenIndex',chosenIdx,...
    'baseline',base,'selected',chosen,'output_folder',out,...
    'calibration_file','STEVE_cycle3_full_reference_1min.csv',...
    'holdout_file','STEVE_20220122_cycles2to7_1min.csv',...
    'selected_on','20220120 cycle 3 only','holdout_evaluated',false);
save(fullfile(out,'adsorption_sensitivity_20220120.mat'),'study','-v7.3');
fprintf('Saved 3 plots, case CSV and MATLAB study to:\n%s\n',out);
fprintf('NEXT (independent Jan 22): holdout = validate_steve_adsorption_holdout(study);\n');
end

function row=metrics(r,ref,name,kind)
t=r.time_min(:);tm=ref.time_min(:);
yM=interp1(tm,ref.CO2_downstream_volpct(:),t,'linear',NaN);
dpM=interp1(tm,ref.bed_dP_Pa(:),t,'linear',NaN);
TCref=[ref.TC2_C(:),ref.TC3_C(:),ref.TC4_C(:)];
TCm=interp1(tm,TCref,t,'linear',NaN);
e=r.adsorption_yout_volpct(:)-yM;
iMid=t>=20 & t<=75 & isfinite(e);
iLate=t>=55 & t<=80 & isfinite(e);
iDP=t>=30 & t<=75 & isfinite(dpM);
iTC=t>=20 & t<=75 & all(isfinite(TCm),2);
assert(nnz(iMid)>20 && nnz(iLate)>20 && nnz(iDP)>20 && nnz(iTC)>20);
rmid=sqrt(mean(e(iMid).^2));
rlate=sqrt(mean(e(iLate).^2));
score=sqrt(0.4*rmid^2+0.6*rlate^2);
dprmse=sqrt(mean((r.pressure_drop_Pa(iDP)-dpM(iDP)).^2));
tcErr=r.wall_TC_C(iTC,:)-TCm(iTC,:);
tcRMSE=sqrt(mean(tcErr(:).^2));
row={name,kind,r.parameters.qMax,r.parameters.kLDF,...
    rmid,rlate,score,r.adsorption_yout_volpct(end),yM(end),...
    dprmse,tcRMSE,r.max_CO2_residual_mol,...
    r.max_total_residual_mol,r.max_Cp_energy_residual_J};
end

function str=ternary(condition,yes,no)
if condition,str=yes;else,str=no;end
end

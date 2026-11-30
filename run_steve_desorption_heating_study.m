function study = run_steve_desorption_heating_study(N)
% RUN_STEVE_DESORPTION_HEATING_STUDY Compare 23 W trial against 35 W baseline.
%
%   study = run_steve_desorption_heating_study;      % N=180 (user baseline)
%   study = run_steve_desorption_heating_study(160); % alternate resolution
%
% Preserves ALL integrated adsorption and desorption conservation meters.
% Recomputes the full cycle for each wall-heating power so changes to the
% thermal history also affect adsorption/desorption kinetics and vacuum flow.
% Temperature calibration is against 20220120 cycle 3, using the 1-minute
% measured wall-thermocouple reference supplied with the full-cycle package.
%
% IMPORTANT LIMITS:
%  - 23 and 35 W are prescribed *effective wall* heating trial powers,
%    NOT experimentally measured electrical heater powers.
%  - Vacuum exhaust composition and pressure are not measured by the
%    downstream sensors in the reference file (port mapping unverified).
%  - Energy ledger validates the implemented Cp-based sensible model,
%    NOT the complete compressible/adsorption thermodynamic first law.
%
if nargin < 1 || isempty(N), N = 180; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
root = fileparts(mfilename('fullpath'));
refFile = fullfile(root,'STEVE_cycle3_full_reference_1min.csv');
assert(isfile(refFile),'Missing experimental reference: %s',refFile);
ref = readtable(refFile);
required = {'time_min','TC2_C','TC3_C','TC4_C'};
for k = 1:numel(required)
    assert(ismember(required{k},ref.Properties.VariableNames), ...
        'Missing experimental column: %s',required{k});
end
assert(all(diff(ref.time_min)>0),'Reference time must be increasing.');

fprintf('\nSTEVE PRESCRIBED DESORPTION HEATING SENSITIVITY\n');
fprintf('---------------------------------------------------\n');
fprintf('Grid N=%d; comparing 35 W baseline against 23 W trial\n',N);
fprintf('Only regeneration heating power is changed.\n');

% Retain the existing physical and bookkeeping verification tests.
test_steve_energy_rhs;
test_steve_energy_budget_identity;
test_steve_full_cycle_switch;
test_steve_desorption_rhs;

r35 = run_steve_integrated_full_cycle(N,35);
r23 = run_steve_integrated_full_cycle(N,23);
assert(abs(r35.parameters.Qregen_total_W-35)<1e-12);
assert(abs(r23.parameters.Qregen_total_W-23)<1e-12);

% Adsorption must remain identical; heat is applied during desorption only.
adsDifference = max(abs(r35.adsorption_yout_volpct(:)-...
                        r23.adsorption_yout_volpct(:)));
assert(adsDifference<1e-9, ...
    'Adsorption CO2 changed between power trials (max delta=%g vol%%).', ...
    adsDifference);

cases = {r35,r23};
powers = [35;23];
refT = [ref.TC2_C(:),ref.TC3_C(:),ref.TC4_C(:)];
refTime = ref.time_min(:);
TCnames = {'TC2','TC3','TC4'};
thresholds = [100,150,190,199];  % 200 C may be approached asymptotically

outDir=fullfile(root,sprintf('results_heating_23_vs_35_N%d',N));
if ~exist(outDir,'dir'),mkdir(outDir);end

% Desorption temperature predictions, aligned to measured coordinates.
curves = cell(2,1); caseRows = cell(2,12);
metricRows = cell(2*3,8);
thresholdRows = cell(2*3*numel(thresholds),6);
mi=0;ti=0;
for c=1:2
    r = cases{c};p = r.parameters;
    assert(numel(r.z_m)==N && numel(r.timeDes_s)==numel(r.heating_W));
    tD = p.tAds/60 + r.timeDes_s(:)/60;
    z = r.z_m(:);
    X = r.desorption_states;
    Tw = X(:,4*N+(1:N))-273.15;
    Ttc = interp1(z,Tw.',p.zTC(:),'linear','extrap').';
    mTc = interp1(refTime,refT,tD,'linear',NaN);
    curves{c} = struct('time_min',tD,'TC_C',Ttc,'measured_C',mTc,...
        'heating_W',r.heating_W(:),'loading_mol_kg',...
        mean(X(:,2*N+(1:N)),2), 'exhaust_mol_s',...
        r.desorption_exhaust_mol_s(:), 'heater_J',X(:,5*N+6));
    % State ordering: 5*N + [CO2-exh, total-exh, boundary, transfer,
    % sorption, heating, wall losses]. Thus +6 is cumulative heater input.
    qAds = mean(r.adsorption_states(end,2*N+(1:N)));
    qDes = mean(X(end,2*N+(1:N)));
    heaterEnergy_J=X(end,5*N+6);
    maxRco2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
    maxRtot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
    maxRenergy=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
    % Tests are numerical safety limits, NOT a declaration of full physics
    % validation or precise experimental predictive accuracy.
    tolCO2=1e-7;tolTotal=1e-7;tolEnergy=1e-3;
    assert(maxRco2<tolCO2, ...
        '%g W failed CO2 conservation: residual %g mol.',powers(c),maxRco2);
    assert(maxRtot<tolTotal, ...
        '%g W failed total-molar conservation: residual %g mol.',powers(c),maxRtot);
    assert(maxRenergy<tolEnergy, ...
        '%g W failed Cp-energy audit: residual %g J.',powers(c),maxRenergy);

    caseRows(c,:) = {powers(c),N,qAds,qDes,qAds-qDes,...
        X(end,5*N+1),X(end,5*N+2),heaterEnergy_J,...
        maxRco2,maxRtot,maxRenergy,r.output_folder};

    for tc=1:3
        good = isfinite(mTc(:,tc)) & isfinite(Ttc(:,tc));
        ramp = good & (tD>=80) & (tD<=120);
        holdMask = good & (tD>=120) & (tD<=160);
        assert(nnz(ramp)>5 && nnz(holdMask)>5, ...
            'Insufficient measured temperature data for %s.',TCnames{tc});
        e = Ttc(:,tc)-mTc(:,tc);
        mi=mi+1;
        metricRows(mi,:) = {powers(c),TCnames{tc},...
            sqrt(mean(e(ramp).^2)),sqrt(mean(e(holdMask).^2)),...
            sqrt(mean(e(good).^2)),mean(e(ramp)),mean(e(holdMask)),e(find(good,1,'last'))};
        refDes = refTime>=80 & refTime<=160;
        for thr=thresholds
            tMeasured = upward_crossing(refTime(refDes),refT(refDes,tc),thr);
            tModeled = upward_crossing(tD,Ttc(:,tc),thr);
            ti=ti+1;
            thresholdRows(ti,:)={powers(c),TCnames{tc},thr,tMeasured,tModeled,...
                tModeled-tMeasured};
        end
    end
end

caseSummary = cell2table(caseRows,'VariableNames',{...
    'Power_W','N','LoadingAfterAds_mol_kg','LoadingAfterDes_mol_kg',...
    'LoadingRegenerated_mol_kg','DesCO2Exhaust_mol','DesTotalExhaust_mol',...
    'HeatingInput_J','MaxCO2Residual_mol','MaxTotalResidual_mol',...
    'MaxCpEnergyResidual_J','ResultsFolder'});
thermalMetrics = cell2table(metricRows,'VariableNames',{...
    'Power_W','Thermocouple','RMSE_Ramp80to120_C','RMSE_Hold120to160_C',...
    'RMSE_FullDes_C','Bias_Ramp80to120_C','Bias_Hold120to160_C','FinalError_C'});
heatingTiming = cell2table(thresholdRows,'VariableNames',{...
    'Power_W','Thermocouple','Threshold_C','Measured_min',...
    'Predicted_min','PredMinusMeasured_min'});

writetable(caseSummary,fullfile(outDir,'23_vs_35_case_summary.csv'));
writetable(thermalMetrics,fullfile(outDir,'23_vs_35_temperature_rmse.csv'));
writetable(heatingTiming,fullfile(outDir,'23_vs_35_threshold_times.csv'));

fprintf('\nCASE SUMMARY (baseline first)\n');disp(caseSummary(:,1:11));
fprintf('\nTEMPERATURE ERRORS (deg C)\n');disp(thermalMetrics);
fprintf('\nHEATING THRESHOLD TIMES (full-cycle min)\n');
disp(heatingTiming(heatingTiming.Threshold_C==150 | ...
    heatingTiming.Threshold_C==190,:));
fprintf('\nBoth cases passed CO2, total-molar, and Cp-energy safety limits.\n');
fprintf('Maximum adsorption outlet CO2 difference: %.3e vol%%\n',adsDifference);

% Figure 1: measured vs 35 W vs 23 W, same axes and units.
f1=figure('Color','w','Name','STEVE: 23 W vs 35 W, thermocouple validation',...
    'Position',[70 70 1100 910]);
for tc=1:3
    subplot(3,1,tc);hold on;
    mask=refTime>=80 & refTime<=160;
    plot(refTime(mask),refT(mask,tc),'Color',[0.45 0.45 0.45],...
        'LineWidth',1.5,'DisplayName','Measured');
    plot(curves{1}.time_min,curves{1}.TC_C(:,tc),...
        'Color',[0.90 0.36 0.14],'LineWidth',1.6,'DisplayName','35 W baseline');
    plot(curves{2}.time_min,curves{2}.TC_C(:,tc),...
        'Color',[0.12 0.44 0.80],'LineWidth',1.6,'DisplayName','23 W trial');
    xlabel('Full-cycle time [min]');ylabel('Wall temperature [C]');
    title(sprintf('%s: measured vs prescribed regeneration heating',TCnames{tc}));
    xlim([80 160]);ylim([10 225]);grid on;legend('Location','best');
end
saveas(f1,fullfile(outDir,'01_thermocouple_comparison.png'));

% Figure 2: thermal control and regeneration response.
f2=figure('Color','w','Name','STEVE: heat input and CO2 regeneration',...
    'Position',[100 100 1080 770]);
tiledlayout(2,2);
nexttile;hold on;
plot(curves{1}.time_min,curves{1}.heating_W,'LineWidth',1.6);
plot(curves{2}.time_min,curves{2}.heating_W,'LineWidth',1.6);
grid on;xlim([80 160]);xlabel('Full-cycle time [min]');ylabel('Heating [W]');
title('Effective wall-heating prescription');legend('35 W','23 W','Location','best');
nexttile;hold on;
plot(curves{1}.time_min,curves{1}.heater_J/1000,'LineWidth',1.6);
plot(curves{2}.time_min,curves{2}.heater_J/1000,'LineWidth',1.6);
grid on;xlim([80 160]);xlabel('Full-cycle time [min]');ylabel('Cumulative heat [kJ]');
title('Total prescribed energy');legend('35 W','23 W','Location','best');
nexttile;hold on;
plot(curves{1}.time_min,curves{1}.loading_mol_kg,'LineWidth',1.6);
plot(curves{2}.time_min,curves{2}.loading_mol_kg,'LineWidth',1.6);
grid on;xlim([80 160]);xlabel('Full-cycle time [min]');ylabel('Loading [mol/kg]');
title('Mean sorbent CO2 loading');legend('35 W','23 W','Location','best');
nexttile;hold on;
plot(curves{1}.time_min,curves{1}.exhaust_mol_s,'LineWidth',1.6);
plot(curves{2}.time_min,curves{2}.exhaust_mol_s,'LineWidth',1.6);
grid on;xlim([80 160]);xlabel('Full-cycle time [min]');ylabel('Exhaust flow [mol/s]');
title('Reverse-flow vacuum exhaust');legend('35 W','23 W','Location','best');
saveas(f2,fullfile(outDir,'02_heating_regeneration_comparison.png'));

% Figure 3: full-cycle conservation plots, separately labeled.
f3=figure('Color','w','Name','STEVE: full-cycle conservation at 23 and 35 W',...
    'Position',[120 120 1060 860]);
resFields = {'CO2_residual_ads_mol','CO2_residual_des_mol';...
    'total_residual_ads_mol','total_residual_des_mol';...
    'Cp_energy_residual_ads_J','Cp_energy_residual_des_J'};
labels = {'CO2 conservation [mol]','Total-molar conservation [mol]',...
    'Cp-based sensible-energy residual [J]'};
for ax=1:3
    subplot(3,1,ax);hold on;
    for c=1:2
        r=cases{c};
        ta=r.timeAds_s(:)/60;
        td=r.parameters.tAds/60+r.timeDes_s(:)/60;
        ya=r.(resFields{ax,1})(:);
        yd=r.(resFields{ax,2})(:);
        plot([ta;td],[ya;yd],'LineWidth',1.5,...
            'DisplayName',sprintf('%g W',powers(c)));
    end
    grid on;xlim([0 160]);xlabel('Full-cycle time [min]');
    ylabel(labels{ax});
    title(labels{ax});legend('Location','best');
end
saveas(f3,fullfile(outDir,'03_full_cycle_conservation_comparison.png'));

study = struct('N',N,'baseline35',r35,'trial23',r23,...
    'caseSummary',caseSummary,'thermalMetrics',thermalMetrics,...
    'heatingTiming',heatingTiming,'output_folder',outDir,...
    'adsorption_CO2_difference_volpct',adsDifference);
save(fullfile(outDir,'heating_sensitivity_results.mat'),'study','-v7.3');
fprintf('\nSaved comparison PNGs, CSV tables, and MAT file to:\n%s\n',outDir);
fprintf('NOTE: heater wattage is assumed effective thermal input, not measured power.\n');
fprintf('NOTE: Cp-based energy ledger is not a complete first-law validation.\n');
end

function timeMin = upward_crossing(t,y,threshold)
% First UPWARD threshold crossing, linear interpolation in time.
t=t(:); y=y(:);valid=isfinite(t)&isfinite(y);
t=t(valid);y=y(valid);timeMin=NaN;
if numel(t)<2,return;end
ix=find(y(1:end-1)<threshold & y(2:end)>=threshold,1,'first');
if isempty(ix),return;end
if y(ix+1)==y(ix),timeMin=t(ix+1);return;end
timeMin=t(ix)+(threshold-y(ix))*(t(ix+1)-t(ix))/(y(ix+1)-y(ix));
end

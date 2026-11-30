function holdout = validate_steve_adsorption_holdout(study)
% VALIDATE_STEVE_ADSORPTION_HOLDOUT  Strict JANUARY 22 holdout, no refitting.
%
%   holdout = validate_steve_adsorption_holdout(study);
%
% The nominal and January 20-selected adsorption trajectories are reused
% exactly as-is. All six Jan 22 hot-bed cycles (2--7) are evaluated at
% their reported minute-by-minute sensor outputs. No operating condition,
% qMax, kLDF, q0, or boundary input is modified based on Jan 22.
%
% This is a cross-day, similar-protocol holdout; not a condition-matched
% simulation. In particular, sensor start transients may be delayed, so
% calibration and held-out scoring exclude the first 20 min.

assert(isstruct(study) && isfield(study,'baseline') && ...
    isfield(study,'selected'), 'Pass the study from run_steve_adsorption_sensitivity.');
assert(isfield(study,'selected_on') && ...
    strcmp(study.selected_on,'20220120 cycle 3 only'), ...
    'This holdout expects a candidate selected using January 20 only.');
root=fileparts(mfilename('fullpath'));
refFile=fullfile(root,'STEVE_20220122_cycles2to7_1min.csv');
assert(isfile(refFile),'Missing independent reference: %s',refFile);
ref=readtable(refFile);
needed={'cycle','time_min','CO2_downstream_volpct','bed_dP_Pa',...
    'TC2_C','TC3_C','TC4_C','CO2_upstream_volpct',...
    'flow_upstream_SLPM'};
for i=1:numel(needed)
    assert(ismember(needed{i},ref.Properties.VariableNames),...
        'Holdout reference missing %s',needed{i});
end
models={study.baseline,study.selected};
labels={'Nominal','Jan20-selected'};
cycles=(2:7)';
rows=cell(numel(cycles)*2,12);
k=0;
for cyc=cycles'
    rc=ref(ref.cycle==cyc,:);
    assert(height(rc)==161 && isequal(rc.time_min(:),(0:160)'),...
        'Cycle %d reference is incomplete.',cyc);
    tObs=rc.time_min(:);
    for c=1:2
        r=models{c};
        t=r.time_min(:);
        measured=interp1(tObs,rc.CO2_downstream_volpct(:),t,'linear',NaN);
        measuredDP=interp1(tObs,rc.bed_dP_Pa(:),t,'linear',NaN);
        measuredTC=interp1(tObs,[rc.TC2_C,rc.TC3_C,rc.TC4_C],...
            t,'linear',NaN);
        err=r.adsorption_yout_volpct(:)-measured;
        maskMid=t>=20 & t<=75 & isfinite(err);
        maskLate=t>=55 & t<=80 & isfinite(err);
        maskDP=t>=30 & t<=75 & isfinite(measuredDP);
        maskTC=t>=20 & t<=75 & all(isfinite(measuredTC),2);
        assert(nnz(maskMid)>20 && nnz(maskLate)>20 && nnz(maskDP)>20);
        rmMid=sqrt(mean(err(maskMid).^2));
        rmLate=sqrt(mean(err(maskLate).^2));
        score=sqrt(.4*rmMid^2+.6*rmLate^2);
        rmDP=sqrt(mean((r.pressure_drop_Pa(maskDP)-...
                       measuredDP(maskDP)).^2));
        eTC=r.wall_TC_C(maskTC,:)-measuredTC(maskTC,:);
        rmTC=sqrt(mean(eTC(:).^2));
        k=k+1;
        win=rc.time_min>=20 & rc.time_min<=75;
        rows(k,:)={cyc,labels{c},r.parameters.qMax,...
            r.parameters.kLDF,rmMid,rmLate,score,rmDP,rmTC,...
            r.adsorption_yout_volpct(end),measured(end),...
            median(rc.CO2_upstream_volpct(win),'omitnan')};
    end
end
metrics=cell2table(rows,'VariableNames',{...
    'Cycle','Case','qMax_mol_kg','kLDF_per_s',...
    'CO2_RMSE_20to75_volpct','CO2_RMSE_55to80_volpct',...
    'CO2_weighted_score_volpct','dP_RMSE_30to75_Pa',...
    'Wall_TC_RMSE_20to75_C','PredCO2_at80_volpct',...
    'MeasuredCO2_at80_volpct','MedianInletCO2_volpct'});

summaryRows=cell(2,7);
for c=1:2
    ix=strcmp(metrics.Case,labels{c});
    summaryRows(c,:)={labels{c},models{c}.parameters.qMax,...
        models{c}.parameters.kLDF,...
        mean(metrics.CO2_RMSE_20to75_volpct(ix)),...
        mean(metrics.CO2_RMSE_55to80_volpct(ix)),...
        mean(metrics.CO2_weighted_score_volpct(ix)),...
        mean(metrics.dP_RMSE_30to75_Pa(ix))};
end
summary=cell2table(summaryRows,'VariableNames',{...
    'Case','qMax_mol_kg','kLDF_per_s',...
    'MeanCO2_RMSE_20to75_volpct','MeanCO2_RMSE_55to80_volpct',...
    'MeanCO2_weighted_score_volpct','MeanDP_RMSE_30to75_Pa'});

out=fullfile(root,sprintf('results_adsorption_20220122_holdout_N%d',study.N));
if ~exist(out,'dir'),mkdir(out);end
writetable(metrics,fullfile(out,'20220122_cycle_by_cycle_metrics.csv'));
writetable(summary,fullfile(out,'20220122_mean_holdout_metrics.csv'));

fprintf('\nSTEVE ADSORPTION: JAN 22 HOLDOUT (NO REFIT)\n');
fprintf('------------------------------------------------\n');
fprintf('Candidate qMax=%.4f, kLDF=%.5g (selected on Jan 20 ONLY).\n',...
    models{2}.parameters.qMax,models{2}.parameters.kLDF);
fprintf('Same Jan 20 inlet/boundary and initial conditions in both models.\n');
fprintf('Six held-out hot-bed cycles: 2--7 (cycle 1 cold-start excluded).\n');
disp(summary);
fprintf('Individual held-out cycles:\n');disp(metrics(:,1:8));
fprintf('Note: unchanged Jan 20 predictions, not Jan 22 condition-matched runs.\n');

% Plot independent cycle 3 and the six-cycle score comparison.
rc=ref(ref.cycle==3,:);
fig=figure('Color','w','Name','STEVE Jan 22 adsorption independent check',...
    'Position',[65 65 1100 830]);
subplot(2,2,1);hold on;
plot(rc.time_min,rc.CO2_downstream_volpct,'Color',[.4 .4 .4],...
    'LineWidth',1.6,'DisplayName','Jan 22 cycle 3 measured');
for c=1:2
    plot(models{c}.time_min,models{c}.adsorption_yout_volpct,...
        'LineWidth',1.5,'DisplayName',labels{c});
end
xlim([0 80]);ylim([0 .35]);grid on;
xlabel('Time [min]');ylabel('CO2 [vol%]');
title('Cycle 3: unchanged Jan 20 model');legend('Location','best');
subplot(2,2,2);hold on;
plot(rc.time_min,rc.CO2_downstream_volpct,'Color',[.4 .4 .4],...
    'LineWidth',1.6);
for c=1:2
    plot(models{c}.time_min,models{c}.adsorption_yout_volpct,'LineWidth',1.5);
end
xlim([40 80]);ylim([0 .16]);grid on;
xlabel('Time [min]');ylabel('CO2 [vol%]');title('Late breakthrough');
subplot(2,2,3);hold on;
plot(rc.time_min,rc.bed_dP_Pa,'Color',[.4 .4 .4],'LineWidth',1.5);
for c=1:2
    plot(models{c}.time_min,models{c}.pressure_drop_Pa,'LineWidth',1.5);
end
xlim([10 80]);grid on;xlabel('Time [min]');ylabel('dP [Pa]');
title('Pressure-drop cross-check');
subplot(2,2,4);hold on;
sc=zeros(numel(cycles),2);
for i=1:numel(cycles)
    for c=1:2
        ix=metrics.Cycle==cycles(i)&strcmp(metrics.Case,labels{c});
        assert(nnz(ix)==1);
        sc(i,c)=metrics.CO2_weighted_score_volpct(ix);
    end
end
bar(cycles,sc,'grouped');grid on;
xlabel('Held-out cycle');ylabel('CO2 weighted score [vol%]');
title('Six independent hot-bed cycles');
legend(labels,'Location','best');
saveas(fig,fullfile(out,'01_20220122_holdout_CO2_dP.png'));

% Report conservation values from the ORIGINAL numerical solutions; the
% held-out data comparison does not independently recompute these ledgers.
conservation=table(labels(:),...
    [models{1}.max_CO2_residual_mol;models{2}.max_CO2_residual_mol],...
    [models{1}.max_total_residual_mol;models{2}.max_total_residual_mol],...
    [models{1}.max_Cp_energy_residual_J;models{2}.max_Cp_energy_residual_J],...
    'VariableNames',{'Case','MaxCO2Residual_mol',...
    'MaxTotalResidual_mol','MaxCpEnergyResidual_J'});
writetable(conservation,fullfile(out,'original_adsorption_conservation.csv'));
holdout=struct('metrics',metrics,'summary',summary,...
    'conservation',conservation,'reference_file',refFile,...
    'cycles',cycles,'output_folder',out,'parameters_refit_on_Jan22',false);
save(fullfile(out,'adsorption_20220122_holdout.mat'),'holdout');
fprintf('Saved Jan 22 holdout tables, plot and MAT report in:\n%s\n',out);
end

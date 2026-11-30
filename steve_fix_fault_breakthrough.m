function faultStudy = steve_fix_fault_breakthrough(faultStudy)
% STEVE_FIX_FAULT_BREAKTHROUGH  Update prior 8-vs-6 SLPM output IN MEMORY.
%
% faultStudy = steve_fix_fault_breakthrough(faultStudy);
%
% Recalculates ONLY post-transient 5% and 10% breakthrough times. Does not
% rerun model physics or alter saved original outputs. Saves corrected
% summary/plot in the existing comparison output directory.
assert(isstruct(faultStudy) && isfield(faultStudy,'nominal') && ...
    isfield(faultStudy,'fault') && isfield(faultStudy,'caseSummary'),...
    'Input must be the earlier reduced-airflow faultStudy structure.');
rs={faultStudy.nominal,faultStudy.fault};
for j=1:2
    r=rs{j}; p=r.parameters;
    tin=r.timeAds_s(:)/60;
    inlet=100*p.yCO2;
    faultStudy.caseSummary.t5pctBreakthrough_min(j)= ...
        steve_late_breakthrough(tin,r.adsorption_yout_volpct,inlet,0.05);
    faultStudy.caseSummary.t10pctBreakthrough_min(j)= ...
        steve_late_breakthrough(tin,r.adsorption_yout_volpct,inlet,0.10);
end
fprintf('\nCORRECTED LATE-ADSORPTION BREAKTHROUGH\n');
disp(faultStudy.caseSummary(:,{'Case','Flow_SLPM','CO2OutAt80_volpct', ...
    't5pctBreakthrough_min','t10pctBreakthrough_min'}));
fprintf('NaN means the post-transient threshold was NOT reached by 80 min.\n');
if isfield(faultStudy,'output_folder') && exist(faultStudy.output_folder,'dir')
    outDir=faultStudy.output_folder;
else
    outDir=fullfile(fileparts(mfilename('fullpath')),'results_fault_corrected');
    if ~exist(outDir,'dir'), mkdir(outDir); end
end
writetable(faultStudy.caseSummary,fullfile(outDir,...
    'fault_case_summary_CORRECTED_late_breakthrough.csv'));
save(fullfile(outDir,'reduced_airflow_corrected_breakthrough.mat'),...
    'faultStudy','-v7.3');
% Visually isolate late breakthrough rather than the early release.
f=figure('Name','STEVE corrected late CO2 breakthrough','Color','w');hold on;
for j=1:2
    p=rs{j}.parameters;
    t=rs{j}.timeAds_s/60;
    plot(t,rs{j}.adsorption_yout_volpct,'LineWidth',1.7);
end
p=rs{1}.parameters;
yline(5*p.yCO2,'--','5% of inlet CO2');
yline(10*p.yCO2,':','10% of inlet CO2');
xlim([20 80]);grid on;
xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
title('Post-transient late breakthrough (early CO2 release excluded)');
legend({'Nominal 8 SLPM','Reduced 6 SLPM','5% of inlet','10% of inlet'},...
    'Location','best');
saveas(f,fullfile(outDir,'corrected_late_breakthrough.png'));
fprintf('Saved corrected table and late-breakthrough plot to: %s\n',outDir);
end

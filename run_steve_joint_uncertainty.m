function joint = run_steve_joint_uncertainty(N,nSamples,flowSLPM,halfWidth,seed)
% RUN_STEVE_JOINT_UNCERTAINTY  Reproducible, simultaneous 4-parameter LHS.
%
%   joint90=run_steve_joint_uncertainty(90,20,8,0.10,20261129);
%   joint90.summary                 % baseline + 20 simultaneous cases
%   joint90.descriptiveSpread       % NOT statistical confidence intervals
%
% All four calibrated parameters vary together in every sample.
% Marginals are independent UNIFORM distributions on an exploratory +/-
% halfWidth band around [5.952 mol/kg, .020 /s, 1.184 mm, 23 W].
% They are *not* measured parameter uncertainties or a posterior.
% Only the first 80+80 minute model cycle is simulated; these are NOT
% steady-periodic cycle sensitivities.
%
% Uses existing steve_sensitivity_full_cycle, with validated checkpoints.
% Original physics and conservation constraints are not modified.
if nargin<1 || isempty(N),N=90;end
if nargin<2 || isempty(nSamples),nSamples=20;end
if nargin<3 || isempty(flowSLPM),flowSLPM=8;end
if nargin<4 || isempty(halfWidth),halfWidth=.10;end
if nargin<5 || isempty(seed),seed=20261129;end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
validateattributes(nSamples,{'numeric'},{'scalar','integer','>=',4,'<=',1000});
validateattributes(flowSLPM,{'numeric'},{'scalar','positive','finite'});
validateattributes(halfWidth,{'numeric'},{'scalar','>',0,'<',.5});
validateattributes(seed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});
assert(exist('steve_sensitivity_full_cycle','file')==2,...
    'Missing verified steve_sensitivity_full_cycle.m (prior OAT add-on).');
root=fileparts(mfilename('fullpath'));
obs=load_refs(root);
parNames={'qMax_molkg','kLDF_s_inv','dHyd_mm','regenPower_W'};
metNames={'qMax_molkg','kLDF_s_inv','dHyd_mm','regenPower_W',...
    'Y80_volpct','NetCO2Retained_mol','Removal_pct','MeanDP_Pa',...
    'Qads_molkg','Qdes_molkg','Regenerated_molkg','VacCO2Exhaust_mol',...
    'HeatingEnergy_kJ','Wall150_des_min','Jan20_CO2RMSE20to75_volpct',...
    'Jan20_CO2RMSE55to80_volpct','Jan20_WeightedCO2Score_volpct',...
    'Jan20_DPRMSE30to75_Pa','Jan22_MeanWeightedCO2Score_volpct',...
    'Jan22_MeanDPRMSE30to75_Pa','MaxCO2Residual_mol',...
    'MaxTotalResidual_mol','MaxCpResidual_J'};
base=[5.952,.020,1.184e-3,23];
U=steve_lhs4(nSamples,seed);
assert(all(all(U>0 & U<1)),'LHS design has values outside (0,1).');
for j=1:4
    assert(isequal(sort(ceil(U(:,j)*nSamples))',(1:nSamples)),...
        'Invalid LHS marginal strata.');
end
values=bsxfun(@times,ones(nSamples,1)+halfWidth*(2*U-1),base);
flowToken=strrep(sprintf('%.3f',flowSLPM),'.','p');
spanToken=strrep(sprintf('%.2f',100*halfWidth),'.','p');
tag=sprintf('joint_s%d_n%d_p%s',seed,nSamples,spanToken);
outDir=fullfile(root,sprintf('results_joint_uncertainty_N%d_flow%sSLPM_%s',N,flowToken,tag));
if exist(outDir,'dir')~=7,mkdir(outDir);end

fprintf('\nSTEVE JOINT PARAMETER EXPLORATION (LATIN HYPERCUBE)\n');
fprintf('N=%d, flow=%.3f SLPM, %d joint samples; +/-%.1f%%, seed=%d.\n',...
    N,flowSLPM,nSamples,100*halfWidth,seed);
fprintf('Independent UNIFORM exploratory parameter ranges; NOT calibrated statistical errors.\n');
fprintf('Same first-cycle initial state; no refitting per sample.\n');

rows=NaN(nSamples+1,numel(metNames));
ycurves=[];times=[];caseNames=cell(nSamples+1,1);filePaths=cell(nSamples+1,1);
for i=0:nSamples
    if i==0
        vals=base;caseNames{1}='baseline';
        cid=[tag '_baseline'];
    else
        vals=values(i,:);
        caseNames{i+1}=sprintf('sample_%03d',i);
        cid=sprintf('%s_i%03d',tag,i);
    end
    fprintf('[%d/%d] %s\n',i+1,nSamples+1,caseNames{i+1});
    [rows(i+1,:),ym,filePaths{i+1}]=...
        steve_joint_case(N,flowSLPM,vals,cid,obs);
    if isempty(ycurves)
        times=(0:0.5:80)';
        ycurves=NaN(numel(times),nSamples+1);
    end
    assert(numel(ym)==numel(times),'Unexpected output time grid.');
    ycurves(:,i+1)=ym;
    % Small CSV checkpoint written after every completed sample.
    partial=[table(caseNames(1:i+1),'VariableNames',{'Case'}),...
        array2table(rows(1:i+1,:),'VariableNames',metNames)];
    writetable(partial,fullfile(outDir,'joint_partial_results.csv'));
end
summary=[table(caseNames,'VariableNames',{'Case'}),...
    array2table(rows,'VariableNames',metNames)];
writetable(summary,fullfile(outDir,'joint_case_summary.csv'));

% Descriptive ensemble percentiles: sample extrema and interpolation of
% sample quantiles. These are NOT coverage or confidence statements.
reported={'Y80_volpct','NetCO2Retained_mol','MeanDP_Pa',...
    'Regenerated_molkg','VacCO2Exhaust_mol','HeatingEnergy_kJ',...
    'Wall150_des_min','Jan20_WeightedCO2Score_volpct',...
    'Jan22_MeanWeightedCO2Score_volpct'};
spread=NaN(numel(reported),7);
for j=1:numel(reported)
    x=summary.(reported{j})(2:end);x=x(isfinite(x));
    spread(j,:)=[summary.(reported{j})(1),min(x),quant(x,.05),...
        quant(x,.5),quant(x,.95),max(x),std(x)];
end
descriptiveSpread=[table(reported','VariableNames',{'Metric'}),...
    array2table(spread,'VariableNames',{'Baseline','SampleMin','SampleP05',...
    'SampleMedian','SampleP95','SampleMax','SampleSD'})];
writetable(descriptiveSpread,fullfile(outDir,'joint_descriptive_spread.csv'));

% Plot all sampled adsorption outlet curves, plus baseline and the Jan20
% calibration dataset, preserving the different units/measurement channels.
fig=figure('Visible','off','Color','w');hold on;
for i=2:size(ycurves,2)
    plot(times,ycurves(:,i),'Color',[.77 .82 .89],...
        'HandleVisibility','off');
end
plot(times,ycurves(:,1),'b-','LineWidth',2);
plot(obs.jan20.time_min,obs.jan20.CO2_out_volpct,'k.',...
    'MarkerSize',8);
xlim([20 80]);grid on;
xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
title(sprintf('Joint parameter scenarios (N=%d; Jan20 calibration data)',N));
legend({'Joint scenarios','Calibrated baseline','Jan20 measured'},...
    'Location','best');
saveas(fig,fullfile(outDir,'joint_CO2_ensemble_vs_Jan20.png'));close(fig);

fig=figure('Visible','off','Color','w');
scatter(summary.Jan20_WeightedCO2Score_volpct(2:end),...
    summary.Jan20_DPRMSE30to75_Pa(2:end),45,'filled');hold on;
plot(summary.Jan20_WeightedCO2Score_volpct(1),...
    summary.Jan20_DPRMSE30to75_Pa(1),'kp',...
    'MarkerSize',13,'MarkerFaceColor','k');
xlabel('Jan20 weighted CO2 error [vol%]');
ylabel('Jan20 pressure RMSE [Pa]');
title('Exploratory fit trade-off (calibration day)');grid on;
legend({'Joint scenarios','Calibrated baseline'},'Location','best');
saveas(fig,fullfile(outDir,'joint_Jan20_CO2_vs_DP_error.png'));close(fig);

joint=struct('N',N,'nSamples',nSamples,'flowSLPM',flowSLPM,...
    'halfWidth',halfWidth,'seed',seed,'base',base,'parameterNames',{parNames},...
    'designU',U,'parameterMatrix',values,'caseNames',{caseNames},...
    'filePaths',{filePaths},'summary',summary,'descriptiveSpread',...
    descriptiveSpread,'adsorptionTime_min',times,'outletCurves_volpct',...
    ycurves,'outputFolder',outDir,'tag',tag,...
    'caution',['Scenario spread only, not statistical confidence interval. ',...
    'Ranges independent hypothetical +/-10%, not measured errors. ',...
    'Jan20 is calibration data; Jan22 cross-day inputs not condition-matched. ',...
    'Single initialized cycle, not periodic state. ',...
    'No humidity or sorption enthalpy. ',...
    'N=90/180 outlet breakthrough remains grid sensitive.']);
save(fullfile(outDir,'joint_uncertainty_study.mat'),'joint','-v7.3');
fprintf('\nJOINT STUDY DESCRIPTIVE SPREAD (NOT CONFIDENCE INTERVALS)\n');
disp(descriptiveSpread);
fprintf('Saved to: %s\n',outDir);
end

function U=steve_lhs4(n,seed)
% Built-in random generator; no Statistics Toolbox dependency.
rs=RandStream('mt19937ar','Seed',seed);
U=zeros(n,4);
for k=1:4
    perm=randperm(rs,n);jitter=rand(rs,n,1);
    U(:,k)=(perm(:)-1+jitter)/n;
end
end

function obs=load_refs(root)
f20=fullfile(root,'steve_cycle3_measured_1min.csv');
f22=fullfile(root,'STEVE_20220122_cycles2to7_1min.csv');
assert(exist(f20,'file')==2 && exist(f22,'file')==2,...
    'Copy both experimental reference CSVs into your MATLAB folder.');
obs.jan20=readtable(f20);obs.jan22=readtable(f22);
need20={'time_min','CO2_out_volpct','bed_dP_Pa'};
need22={'cycle','time_min','CO2_downstream_volpct','bed_dP_Pa'};
assert(all(ismember(need20,obs.jan20.Properties.VariableNames)),...
    'Unexpected Jan20 CSV column headers.');
assert(all(ismember(need22,obs.jan22.Properties.VariableNames)),...
    'Unexpected Jan22 CSV column headers.');
for c=2:7
    rc=obs.jan22(obs.jan22.cycle==c,:);
    assert(height(rc)>=81 && all(ismember((0:80)',rc.time_min)),...
        'Jan22 cycle %d missing adsorption minutes 0-80.',c);
end
end

function v=quant(x,p)
x=sort(x(:));n=numel(x);assert(n>0);
if n==1,v=x;return;end
u=1+(n-1)*p;lo=floor(u);hi=ceil(u);
v=x(lo)+(u-lo)*(x(hi)-x(lo));
end

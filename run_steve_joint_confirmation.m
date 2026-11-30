function conf = run_steve_joint_confirmation(jointScreen,Nfine,nConfirm)
% RUN_STEVE_JOINT_CONFIRMATION  Repeat selected LHS points at finer N.
%
%   confirm180=run_steve_joint_confirmation(joint90,180,8);
%   confirm180.gridComparison
%   confirm180.fineSummary
%
% Selection is pre-declared by response extrema at the SCREENING GRID,
% not selected using fine-grid results or experimental validation scores.
% This provides a numerical-resolution cross-check, not a new fit.
assert(isstruct(jointScreen) && isfield(jointScreen,'parameterMatrix') && ...
    isfield(jointScreen,'summary') && isfield(jointScreen,'tag') &&...
    isfield(jointScreen,'N'), 'Pass run_steve_joint_uncertainty output.');
if nargin<2 || isempty(Nfine),Nfine=180;end
if nargin<3 || isempty(nConfirm),nConfirm=8;end
validateattributes(Nfine,{'numeric'},{'scalar','integer','>=',5});
validateattributes(nConfirm,{'numeric'},{'scalar','integer','>=',2});
assert(Nfine>jointScreen.N,'Confirmation N must exceed screening N.');
M=jointScreen.nSamples;
nConfirm=min(nConfirm,M);
assert(size(jointScreen.parameterMatrix,1)==M && ...
    height(jointScreen.summary)==M+1,'Screening results inconsistent.');

% Screening-only deterministic selection: six physical extremes, then
% lowest CO2 calibration error, then nearest-to-centre parameter vector.
s=jointScreen.summary;
vY=s.Y80_volpct(2:end);vDP=s.MeanDP_Pa(2:end);
vHeat=s.Wall150_des_min(2:end);vErr=s.Jan20_WeightedCO2Score_volpct(2:end);
[~,minY]=min(vY);[~,maxY]=max(vY);
[~,minDP]=min(vDP);[~,maxDP]=max(vDP);
[~,fastHeat]=min(vHeat);[~,slowHeat]=max(vHeat);
[~,bestErr]=min(vErr);
normalized=bsxfun(@rdivide,jointScreen.parameterMatrix,jointScreen.base)-1;
[~,centre]=min(sum(normalized.^2,2));
priority=[minY,maxY,minDP,maxDP,fastHeat,slowHeat,bestErr,centre];
% Keep first occurrence, then fill any duplicate selections by sample index.
selected=unique(priority,'stable');
for k=1:M
    if numel(selected)>=nConfirm,break;end
    if ~ismember(k,selected),selected(end+1)=k;end %#ok<AGROW>
end
selected=selected(1:nConfirm);

root=fileparts(mfilename('fullpath'));
obs=struct('jan20',readtable(fullfile(root,'steve_cycle3_measured_1min.csv')),...
    'jan22',readtable(fullfile(root,'STEVE_20220122_cycles2to7_1min.csv')));
flow=jointScreen.flowSLPM;
flowToken=strrep(sprintf('%.3f',flow),'.','p');
outDir=fullfile(root,sprintf('results_joint_confirmation_N%d_flow%sSLPM_%s',...
    Nfine,flowToken,jointScreen.tag));
if exist(outDir,'dir')~=7,mkdir(outDir);end

names=jointScreen.summary.Properties.VariableNames;
assert(strcmp(names{1},'Case'),'Unexpected screen table format.');
metrics=names(2:end);
rows=NaN(nConfirm+1,numel(metrics));
ids=cell(nConfirm+1,1);idxInScreen=[1,selected+1];
filePaths=cell(nConfirm+1,1);
fprintf('\nSTEVE HIGHER-GRID CONFIRMATION\n');
fprintf('Selected %d of %d joint samples, N=%d -> N=%d.\n',...
    nConfirm,M,jointScreen.N,Nfine);
fprintf('Fixed parameter vectors; same original conservation requirements.\n');
for k=1:nConfirm+1
    screenIdx=idxInScreen(k);
    if k==1
        vals=jointScreen.base;ids{k}='baseline';
        cid=[jointScreen.tag '_baseline'];
    else
        sample=selected(k-1);
        vals=jointScreen.parameterMatrix(sample,:);
        ids{k}=sprintf('sample_%03d',sample);
        cid=sprintf('%s_i%03d',jointScreen.tag,sample);
    end
    fprintf('[%d/%d] N%d %s\n',k,nConfirm+1,Nfine,ids{k});
    [rows(k,:),~,filePaths{k}]=steve_joint_case(Nfine,flow,vals,cid,obs);
    interim=[table(ids(1:k),'VariableNames',{'Case'}),...
        array2table(rows(1:k,:),'VariableNames',metrics)];
    writetable(interim,fullfile(outDir,'confirmation_partial.csv'));
end
fineSummary=[table(ids,'VariableNames',{'Case'}),...
    array2table(rows,'VariableNames',metrics)];
writetable(fineSummary,fullfile(outDir,'confirmation_Nfine_results.csv'));
coarse=jointScreen.summary(idxInScreen,:);

deltaY=fineSummary.Y80_volpct-coarse.Y80_volpct;
relativeY=100*deltaY./max(abs(fineSummary.Y80_volpct),1e-12);
deltaRetainedPct=100*(fineSummary.NetCO2Retained_mol-...
    coarse.NetCO2Retained_mol)./max(abs(fineSummary.NetCO2Retained_mol),1e-12);
deltaDPPct=100*(fineSummary.MeanDP_Pa-coarse.MeanDP_Pa)./...
    max(abs(fineSummary.MeanDP_Pa),1e-12);
deltaCo2Fit=fineSummary.Jan20_WeightedCO2Score_volpct-...
    coarse.Jan20_WeightedCO2Score_volpct;
deltaJan22Fit=fineSummary.Jan22_MeanWeightedCO2Score_volpct-...
    coarse.Jan22_MeanWeightedCO2Score_volpct;
gridComparison=table(ids,idxInScreen(:)-1,...
    coarse.Y80_volpct,fineSummary.Y80_volpct,deltaY,relativeY,...
    deltaRetainedPct,deltaDPPct,deltaCo2Fit,deltaJan22Fit,...
    'VariableNames',{'Case','SampleIndex_0MeansBaseline',...
    'Y80_coarse_volpct','Y80_fine_volpct','DeltaY80_fineMinusCoarse_volpct',...
    'DeltaY80_vsFine_pct','DeltaNetRetained_vsFine_pct',...
    'DeltaMeanDP_vsFine_pct','DeltaJan20WeightedCO2RMSE_volpct',...
    'DeltaJan22WeightedCO2RMSE_volpct'});
writetable(gridComparison,fullfile(outDir,'confirmation_grid_differences.csv'));

fig=figure('Visible','off','Color','w');hold on;
scatter(coarse.qMax_molkg,coarse.Y80_volpct,65,'o','filled');
scatter(fineSummary.qMax_molkg,fineSummary.Y80_volpct,65,'^','filled');
xlabel('qMax [mol/kg]');ylabel('Outlet CO2 after 80 min [vol%]');
title('Joint parameter cases: screening vs higher grid');grid on;
legend({sprintf('N=%d',jointScreen.N),sprintf('N=%d',Nfine)},...
    'Location','best');
saveas(fig,fullfile(outDir,'joint_90vs180_comparison.png'));close(fig);

conf=struct('screenN',jointScreen.N,'fineN',Nfine,...
    'selectedSampleIndices',selected,'screenRows',coarse,...
    'fineSummary',fineSummary,'gridComparison',gridComparison,...
    'resultFiles',{filePaths},'outputFolder',outDir,...
    'interpretation',['Only selected exploratory joint scenarios were ',...
    'recalculated on a finer grid. No Bayesian UQ or confidence intervals; ',...
    'Jan20 informed calibration; Jan22 protocol not condition-matched.']);
save(fullfile(outDir,'joint_confirmation_results.mat'),'conf','-v7.3');
fprintf('\nFINE-GRID CONFIRMATION RESULTS\n');
disp(gridComparison);
fprintf('Saved to: %s\n',outDir);
end

function study = run_steve_parameter_sensitivity(N,flowSLPM,relativePerturbation)
% RUN_STEVE_PARAMETER_SENSITIVITY  Calibrated full-cycle OAT sensitivity.
%
% study=run_steve_parameter_sensitivity(90,8,0.10);  % screening
% study=run_steve_parameter_sensitivity(180,8,0.10); % manuscript analysis
% study=run_steve_parameter_sensitivity(180,6,0.10); % optional fault case
%
% One-at-a-time +/- perturbations around the selected calibration:
% qMax=5.952 mol/kg, kLDF=0.020 /s, effective Ergun hydraulic
% diameter=1.184 mm, maximum prescribed regen wall power=23 W.
% Simulates the SAME first 80+80 min cycle as the verified grid study;
% initial residual loading and temperatures remain fixed across cases.
% This is LOCAL DETERMINISTIC SENSITIVITY, NOT a probability distribution
% or uncertainty interval. Repeated-cycle sensitivities are NOT computed.
%
% The extra hydraulic override is implemented in a separate worker derived
% from the existing full-cycle runner. It consistently recalculates Ergun
% coefficients AND the initial pressure profile. Original model untouched.
% Per-case MAT/CSV checkpoints let the sweep resume after interruption.
%
% CAUTION: omitted sorption enthalpy, humidity, and vacuum hardware are
% structural model uncertainties not represented by these four variations.

if nargin<1 || isempty(N),N=90;end
if nargin<2 || isempty(flowSLPM),flowSLPM=8;end
if nargin<3 || isempty(relativePerturbation),relativePerturbation=.10;end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
validateattributes(flowSLPM,{'numeric'},...
    {'scalar','real','finite','positive'});
validateattributes(relativePerturbation,{'numeric'},...
    {'scalar','real','finite','>',0,'<',0.5});

root=fileparts(mfilename('fullpath'));
flowToken=strrep(sprintf('%.3f',flowSLPM),'.','p');
deltaToken=strrep(sprintf('%.2f',100*relativePerturbation),'.','p');
outDir=fullfile(root,sprintf('results_parameter_sensitivity_N%d_flow%sSLPM',N,flowToken));
if ~exist(outDir,'dir'),mkdir(outDir);end
names={'qMax','kLDF','dHyd','regenPower'};
units={'mol/kg','s^-1','m','W'};
baseValues=[5.952,.020,1.184e-3,23];
numCases=9;
ids=cell(numCases,1); changed=cell(numCases,1);
inputValues=NaN(numCases,1); multipliers=NaN(numCases,1);
values=repmat(baseValues,numCases,1);
ids{1}='baseline';changed{1}='none';inputValues(1)=NaN;
multipliers(1)=1;
for j=1:4
    for side=1:2
        k=2*(j-1)+side+1;
        if side==1,signToken='minus';sgn=-1;
        else,signToken='plus';sgn=1;end
        ids{k}=sprintf('%s_%s_%spct',names{j},signToken,deltaToken);
        changed{k}=names{j};
        values(k,j)=baseValues(j)*(1+sgn*relativePerturbation);
        multipliers(k)=1+sgn*relativePerturbation;
        inputValues(k)=values(k,j);
    end
end

fprintf('\nSTEVE PARAMETER SENSITIVITY: CALIBRATED FULL CYCLE\n');
fprintf('---------------------------------------------------\n');
fprintf('N=%d, inlet=%.3f SLPM, 80+80 min, max heater=23 W baseline.\n',N,flowSLPM);
fprintf('One-at-a-time +/-%.2f%% on %s.\n',100*relativePerturbation,strjoin(names,', '));
fprintf('Only the selected parameter changes per trial. No refitting.\n');
fprintf('Using partitioned desorption and requiring original conservation tolerances.\n');
fprintf('Sensitivity ranges are illustrative, NOT measured uncertainty intervals.\n');

runs=cell(numCases,1);
for k=1:numCases
    pars=values(k,:);
    baseline=(k==1);
    if baseline
        fprintf('\n[%d/%d] Baseline: checking saved calibrated full cycle...\n',k,numCases);
        r=try_original_baseline(root,N,flowSLPM,baseValues);
    else
        r=[];
    end
    trialFile=fullfile(outDir,ids{k},'integrated_full_cycle_results.mat');
    if isempty(r) && exist(trialFile,'file')==2
        try
            saved=load(trialFile,'results');
            rCandidate=saved.results;
            verify_result(rCandidate,N,flowSLPM,pars);
            r=rCandidate;
            fprintf('[%d/%d] Reusing verified %s checkpoint.\n',k,numCases,ids{k});
        catch ME
            warning('Ignoring invalid checkpoint %s: %s',ids{k},ME.message);
        end
    end
    if isempty(r)
        fprintf('[%d/%d] Solving %s (%.5g %s).\n',...
            k,numCases,ids{k},pars(max(1,ceil((k-1)/2))),...
            units{max(1,ceil((k-1)/2))});
        figsBefore=findall(0,'Type','figure');
        chem=struct('qMax',pars(1),'kLDF',pars(2));
        r=steve_sensitivity_full_cycle(N,pars(4),chem,flowSLPM,pars(3),ids{k});
        close_new_figures(figsBefore);
    end
    verify_result(r,N,flowSLPM,pars);
    runs{k}=r;
    fprintf('  Checks passed: Y80=%.6g vol%%; ads net=%.6g mol.\n',...
        r.adsorption_yout_volpct(end),...
        r.parameters.nDotIn*r.parameters.yCO2*r.parameters.tAds - ...
        r.adsorption_states(end,5*N+1));
end

metricKeys={'Y80_volpct','LateT5_min','NetRetained_mol',...
    'Removal_pct','MeanDP_Pa','Qads_molkg','Qdes_molkg',...
    'Regenerated_molkg','VacExhaustCO2_mol','Heat_kJ',...
    'Wall150_des_min','BedT80_C','YoutRMSE20_80_vsBaseline_volpct',...
    'MaxCO2Residual_mol','MaxTotalResidual_mol','MaxCpResidual_J'};
metricVals=NaN(numCases,numel(metricKeys));
for k=1:numCases
    metricVals(k,:)=extract_metrics(runs{k},runs{1});
end
caseTable=[table(ids,changed,inputValues,multipliers,...
    'VariableNames',{'Case','ChangedParameter','InputValue','FactorVsBaseline'}),...
    array2table(metricVals,'VariableNames',metricKeys)];

% Centered finite-difference normalized response elasticity:
% E = (Y_plus - Y_minus)/(2*delta*Y_baseline).
% Undefined for zero or non-finite baseline responses and for threshold
% times not reached; retain NaN rather than substituting 80 minutes.
focus={'Y80_volpct','NetRetained_mol','MeanDP_Pa',...
    'Regenerated_molkg','VacExhaustCO2_mol','Heat_kJ',...
    'Wall150_des_min','BedT80_C'};
numFocus=numel(focus);
longParam=cell(4*numFocus,1);longMetric=cell(4*numFocus,1);
sv=NaN(4*numFocus,6);elastMatrix=NaN(4,numFocus);
for j=1:4
    m=2*j; p=2*j+1;
    for h=1:numFocus
        idx=find(strcmp(metricKeys,focus{h}),1);
        v0=metricVals(1,idx);vm=metricVals(m,idx);vp=metricVals(p,idx);
        s=(j-1)*numFocus+h;
        longParam{s}=names{j};longMetric{s}=focus{h};
        absDerivative=(vp-vm)/(2*relativePerturbation*baseValues(j));
        elast=(vp-vm)/(2*relativePerturbation*v0);
        if ~isfinite(elast) || abs(v0)<1e-12,elast=NaN;end
        elastMatrix(j,h)=elast;
        sv(s,:)=[v0,vm,vp,absDerivative,elast,100*(vp-vm)/max(abs(v0),1e-12)];
    end
end
sensTable=[table(longParam,longMetric,...
    'VariableNames',{'Parameter','Metric'}),...
    array2table(sv,'VariableNames',{'Baseline','Minus','Plus',...
    'DerivativePerInputUnit','NormalizedElasticity','PlusMinusSpan_pctBaseline'})];

fprintf('\nSENSITIVITY TRIAL SUMMARY\n');
disp(caseTable(:,{'Case','Y80_volpct','NetRetained_mol','MeanDP_Pa',...
    'Regenerated_molkg','VacExhaustCO2_mol','Heat_kJ','Wall150_des_min'}));
fprintf('\nCENTERED NORMALIZED SENSITIVITY (dimensionless)\n');
elastTable=[table(names','VariableNames',{'Parameter'}),...
    array2table(elastMatrix,'VariableNames',focus)];
disp(elastTable);
fprintf('Interpretation: elasticity +1 means ~1%% response increase for 1%% parameter increase locally.\n');
fprintf('NaN for undefined or unreached threshold; not zero.\n');

writetable(caseTable,fullfile(outDir,'sensitivity_cases.csv'));
writetable(sensTable,fullfile(outDir,'sensitivity_elasticities.csv'));
writetable(elastTable,fullfile(outDir,'sensitivity_matrix.csv'));
make_figures(runs,ids,names,elastMatrix,focus,outDir);
study=struct('N',N,'flow_SLPM',flowSLPM,'relative_perturbation',...
    relativePerturbation,'parameter_names',{names},'base_values',baseValues,...
    'runs',{runs},'caseSummary',caseTable,'sensitivities',sensTable,...
    'elasticityMatrix',elastMatrix,'output_folder',outDir,...
    'cautions',['Deterministic one-factor perturbations, not probability ',...
    'intervals; cold/hot initial conditions fixed to first cycle, not ',...
    'repeated-cycle periodic endpoints; heat of sorption and humidity ',...
    'neglected; 180-cell late CO2 remains grid sensitive.']);
save(fullfile(outDir,'parameter_sensitivity_study.mat'),'study','-v7.3');
fprintf('Saved sensitivity CSVs, figures and MAT to:\n%s\n',outDir);
end

function r=try_original_baseline(root,N,flow,baselines)
r=[];
pt='23p000';qt='5p95200';kt='0p02000';
ft=strrep(sprintf('%.3f',flow),'.','p');
baseName=sprintf('results_full_cycle_%sW_N%d_qMax%s_k%s_flow%sSLPM',...
    pt,N,qt,kt,ft);
for suffix={'','_fastQ'}
    candidate=fullfile(root,[baseName,suffix{1}],...
        'integrated_full_cycle_results.mat');
    if exist(candidate,'file')~=2,continue;end
    try
        saved=load(candidate,'results');
        verify_result(saved.results,N,flow,baselines);
        r=saved.results;
        fprintf('  Reusing validated baseline: %s\n',candidate);
        return;
    catch ME
        warning('Saved baseline is not valid: %s',ME.message);
    end
end
end

function verify_result(r,N,flow,vals)
assert(isstruct(r) && isfield(r,'parameters') && ...
    isfield(r,'adsorption_states') && isfield(r,'desorption_states'),...
    'Incomplete trial result.');
p=r.parameters;
assert(p.N==N && abs(p.Qstd*60000-flow)<1e-8,...
    'Grid or flow mismatch in sensitivity result.');
assert(abs(p.qMax-vals(1))<1e-10 && ...
       abs(p.kLDF-vals(2))<1e-12 && ...
       abs(p.dParticle-vals(3))<1e-12 && ...
       abs(p.Qregen_total_W-vals(4))<1e-10,...
       'Parameter mismatch in sensitivity result.');
assert(abs(p.Pdes-20*133.322368)<1e-3 && ...
    p.includeHeatOfAdsorption==false && p.includeDesorptionHeat==false,...
    'Vacuum or thermal assumption changed; cannot compare calibrated trials.');
assert(abs(r.timeAds_s(end)-p.tAds)<1e-6 && ...
    abs(r.timeDes_s(end)-p.tDes)<1e-6,...
    'Incomplete adsorption or desorption time history.');
assert(size(r.adsorption_states,2)==5*N+7 && ...
    size(r.desorption_states,2)==5*N+7,...
    'Incorrect stored state dimensions.');
required={'CO2_residual_ads_mol','CO2_residual_des_mol',...
    'total_residual_ads_mol','total_residual_des_mol',...
    'Cp_energy_residual_ads_J','Cp_energy_residual_des_J'};
assert(all(isfield(r,required)),'Missing conservation audit fields.');
co2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
tot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
cp=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
assert(isfinite(co2) && isfinite(tot) && isfinite(cp) && ...
    co2<1e-7 && tot<1e-7 && cp<1e-3,...
    'A trial failed mass or Cp-energy numerical conservation checks.');
end

function vals=extract_metrics(r,base)
p=r.parameters;N=p.N;idx=5*N+2;
a=r.adsorption_states;d=r.desorption_states;
t=r.timeAds_s(:)/60;
CO2in=p.nDotIn*p.yCO2*p.tAds;
CO2out=a(end,idx-1);
net=CO2in-CO2out;
assert(net>=-1e-8 && CO2in>0,'Nonphysical integrated CO2 result.');
y80=r.adsorption_yout_volpct(end);
t5=steve_late_breakthrough(t,r.adsorption_yout_volpct,100*p.yCO2,.05);
meanDP=calc_dp(r);
mid=(t>=30 & t<=75);
qAds=mean(a(end,2*N+1:3*N));qDes=mean(d(end,2*N+1:3*N));
T80=mean(a(end,3*N+1:4*N))-273.15;
wallT=mean(d(:,4*N+1:5*N),2)-273.15;
wall150=upward_crossing(r.timeDes_s(:)/60,wallT,150);
mask=t>=20 & t<=80;
assert(isequal(r.timeAds_s(:),base.timeAds_s(:)),...
    'Adsorption output time grids differ.');
rmse=sqrt(mean((r.adsorption_yout_volpct(mask)-...
    base.adsorption_yout_volpct(mask)).^2));
co2R=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
totR=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
cpR=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
vals=[y80,t5,net,100*net/CO2in,mean(meanDP(mid)),qAds,qDes,...
    qAds-qDes,d(end,idx-1),d(end,idx+4)/1e3,...
    wall150,T80,rmse,co2R,totR,cpR];
end

function dp=calc_dp(r)
p=r.parameters;N=p.N;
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

function out=upward_crossing(t,y,threshold)
t=t(:);y=y(:);out=NaN;
idx=find(y(1:end-1)<threshold & y(2:end)>=threshold,1,'first');
if isempty(idx),return;end
out=t(idx)+(threshold-y(idx))*(t(idx+1)-t(idx))/(y(idx+1)-y(idx));
end

function make_figures(runs,ids,names,elasticity,focus,outDir)
% Four response panels: baseline vs both perturbations in each parameter.
f=figure('Visible','off','Color','w','Name','STEVE sensitivity CO2');
for j=1:4
    subplot(2,2,j);hold on;
    indices=[1,2*j,2*j+1];
    for k=indices
        rr=runs{k};plot(rr.timeAds_s/60,rr.adsorption_yout_volpct,...
            'LineWidth',1.4);
    end
    xlim([20,80]);grid on;
    xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
    title(sprintf('%s sensitivity',names{j}),'Interpreter','none');
    legend({'Baseline','Minus','Plus'},'Location','best');
end
saveas(f,fullfile(outDir,'sensitivity_late_outlet_CO2.png'));
close(f);
% Dimensionless local elasticities, one row per uncertain parameter.
f=figure('Visible','off','Color','w','Name','STEVE sensitivity elasticities');
imagesc(elasticity);colorbar;
set(gca,'YTick',1:4,'YTickLabel',names,'XTick',1:numel(focus),...
    'XTickLabel',focus,'XTickLabelRotation',45);
xlabel('Response metric');ylabel('Perturbed parameter');
title('Centered local normalized sensitivity (signed)');
set(f,'Position',[100 100 1130 490]);
saveas(f,fullfile(outDir,'sensitivity_normalized_elasticities.png'));
close(f);
end

function close_new_figures(before)
after=findall(0,'Type','figure');
for i=1:numel(after)
    if ~any(after(i)==before),close(after(i));end
end
end

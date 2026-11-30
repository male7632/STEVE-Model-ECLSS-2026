function gridStudy = run_steve_calibrated_grid_convergence(Nlist, priorFaultStudy)
% RUN_STEVE_CALIBRATED_GRID_CONVERGENCE
% Full-cycle spatial-resolution verification for STEVE 8 and 6 SLPM.
%
%   gridStudy = run_steve_calibrated_grid_convergence;
%   gridStudy = run_steve_calibrated_grid_convergence([90 180 360]);
%   gridStudy = run_steve_calibrated_grid_convergence([90 180 360], faultStudy);
%
% Optional priorFaultStudy reuses the already completed N=180 nominal/fault
% runs IF matching calibrated parameters and exact flows are found.
% Otherwise, look for saved matching full-cycle MAT files and resume missing
% runs only. Unlike the fault study,
% this script changes ONLY numerical spatial resolution N; both inlet flows
% are run independently at each N. It does not refit any model parameters.
%
% Fixed calibration:
% qMax 5.952 mol/kg, kLDF 0.020/s, hydraulic diameter 1.184 mm,
% 23 W prescribed max heating, 20 Torr vacuum, 80+80 minute cycle.
%
% Reports grid-to-grid changes in CO2 breakthrough, total retained CO2,
% pressure drop, bed temperatures, loading, regeneration and energy, with
% the CO2/total/Cp energy conservation checks at every N and flow.
%
% CAUTION: grid convergence establishes numerical robustness, not whether
% the simplified gas/sorbent thermodynamics are physically complete.

if nargin<1 || isempty(Nlist), Nlist=[90 180 360]; end
Nlist=Nlist(:)';
validateattributes(Nlist,{'numeric'},{'vector','real','finite','integer','>=',5});
assert(numel(Nlist)>=2 && all(diff(Nlist)>0),...
    'Nlist must have at least two strictly increasing integer grid sizes.');
if nargin<2, priorFaultStudy=[]; end
assert(isempty(priorFaultStudy) || isstruct(priorFaultStudy),...
    'Optional second input must be a prior faultStudy structure.');

root=fileparts(mfilename('fullpath'));
flowValues=[8,6];
fixChem=struct('qMax',5.952,'kLDF',0.020);
power_W=23;
numberN=numel(Nlist);
runs=cell(numberN,2);
labels=arrayfun(@(n)sprintf('N = %d',n),Nlist,'UniformOutput',false);
nameToken=sprintf('%d_',Nlist);nameToken=nameToken(1:end-1);
outDir=fullfile(root,['results_calibrated_grid_convergence_N' nameToken]);
if ~exist(outDir,'dir'),mkdir(outDir);end

fprintf('\nSTEVE CALIBRATED FULL-CYCLE GRID CONVERGENCE\n');
fprintf('--------------------------------------------------\n');
fprintf('Grids: %s; flows: 8 and 6 SLPM; 23 W max heating.\n',mat2str(Nlist));
fprintf('qMax=5.952, kLDF=0.02, dHyd=1.184 mm, 20 Torr.\n');
fprintf('All calibration parameters locked; ONLY N changes within a flow.\n');
test_steve_late_breakthrough;
test_steve_energy_rhs;
test_steve_energy_budget_identity;
test_steve_full_cycle_switch;
test_steve_desorption_rhs;

mN=numel(Nlist)*numel(flowValues);
caseNames=cell(mN,1);
metricValues=NaN(mN,18);
metricKeys={'N','Flow_SLPM','CO2OutAt80_volpct','LateT5_min','LateT10_min',...
    'AdsCO2In_mol','AdsCO2Out_mol','AdsNetCO2Retained_mol','AdsRemoval_pct',...
    'MeanDP30to75_Pa','MeanBedT80_C','LoadingAfterAds_mol_kg',...
    'LoadingAfterDes_mol_kg','LoadingRegenerated_mol_kg',...
    'ContinuousVacCO2_mol','HeatingEnergy_kJ',...
    'MaxCO2Residual_mol','MaxTotalResidual_mol'};
assert(numel(metricKeys)==size(metricValues,2));
energyResidual=NaN(mN,1);
for i=1:numberN
    Ni=Nlist(i);
    for j=1:2
        flow=flowValues(j);
        reused=false;
        if Ni==180 && ~isempty(priorFaultStudy) && ...
                all(isfield(priorFaultStudy,{'nominal','fault'}))
            if j==1, candidate=priorFaultStudy.nominal;
            else, candidate=priorFaultStudy.fault; end
            reused=is_calibrated(candidate,Ni,flow);
        end
        % Resume from fully saved runs in THIS model folder, even after a
        % MATLAB restart. Each full-cycle run saves its own MAT result file
        % only after successful completion. Strict parameter verification
        % prevents silently mixing different calibration settings.
        if ~reused
            powerTag=strrep(sprintf('%.3f',power_W),'.','p');
            qTag=strrep(sprintf('%.5f',fixChem.qMax),'.','p');
            kTag=strrep(sprintf('%.5f',fixChem.kLDF),'.','p');
            flowTag=strrep(sprintf('%.3f',flow),'.','p');
            resultFolder=sprintf(['results_full_cycle_%sW_N%d_' ...
                'qMax%s_k%s_flow%sSLPM'],...
                powerTag,Ni,qTag,kTag,flowTag);
            savedPath=fullfile(root,resultFolder,...
                'integrated_full_cycle_results.mat');
            if exist(savedPath,'file')~=2 && Ni>=360 && flow==6
                % The accelerated variant saves in a distinct folder,
                % preventing any overwrite of the original solver results.
                savedPath=fullfile(root,[resultFolder '_fastQ'],...
                    'integrated_full_cycle_results.mat');
            end
            if exist(savedPath,'file')==2
                try
                    saved=load(savedPath,'results');
                    if isfield(saved,'results') && ...
                            is_calibrated(saved.results,Ni,flow) && ...
                            is_complete_result(saved.results)
                        candidate=saved.results;
                        reused=true;
                        fprintf('[%d/%d] Verified saved result: %s\n',...
                            (i-1)*2+j,mN,savedPath);
                    else
                        warning('Ignoring incomplete or mismatched result: %s',savedPath);
                    end
                catch ME
                    warning('Cannot load prior result (%s). Rerunning. %s',...
                        savedPath,ME.message);
                end
            end
        end
        if reused
            fprintf('\n[%d/%d] Reusing verified N=%d, flow=%g SLPM result.\n',...
                (i-1)*2+j,mN,Ni,flow);
            r=candidate;
        else
            fprintf('\n[%d/%d] Running full cycle N=%d, flow=%g SLPM.\n',...
                (i-1)*2+j,mN,Ni,flow);
            figsBefore=findall(0,'Type','figure');
            if Ni>=360 && flow==6
                fprintf('Using partitioned desorption to avoid the expensive global-meter Jacobian.\n');
                r=run_steve_integrated_full_cycle(Ni,power_W,fixChem,flow,true);
            else
                r=run_steve_integrated_full_cycle(Ni,power_W,fixChem,flow);
            end
            close_new_figures(figsBefore);
        end
        assert(is_calibrated(r,Ni,flow),...
            'Unexpected model parameter changed in N=%d, flow=%g case.',Ni,flow);
        assert(numel(r.timeAds_s)>1 && numel(r.timeDes_s)>1);
        runs{i,j}=r;
        k=(i-1)*2+j;
        if j==1, caseNames{k}='Nominal 8 SLPM';
        else, caseNames{k}='Reduced 6 SLPM'; end
        [vals,eResidual]=extract_metrics(r);
        metricValues(k,:)=vals;
        energyResidual(k)=eResidual;
        assert(vals(end-1)<1e-7 && vals(end)<1e-7 && eResidual<1e-3,...
            'Mass or Cp-energy conservation threshold exceeded at N=%d flow=%g.',Ni,flow);
    end
end

caseSummary=[table(caseNames,'VariableNames',{'Case'}),...
    array2table(metricValues,'VariableNames',metricKeys)];
caseSummary.MaxCpEnergyResidual_J=energyResidual;

% Consecutive-grid change metrics computed separately for each inlet flow.
numPairs=(numberN-1)*2;
changeRows=NaN(numPairs,13);
changeKeys={'Flow_SLPM','Ncoarse','Nfine','DeltaY80_abs_volpct',...
    'DeltaY80_relative_pct','YoutRMSE20to80_volpct',...
    'DeltaNetCO2Retained_pct','DeltaDP30to75_pct',...
    'DeltaMeanBedT80_C','DeltaLoadingAfterAds_pct',...
    'DeltaRegeneratedLoading_pct','DeltaVacCO2Exhaust_pct',...
    'DeltaHeatingEnergy_pct'};
for j=1:2
    for i=1:numberN-1
        a=metricValues((i-1)*2+j,:);
        b=metricValues(i*2+j,:);
        ra=runs{i,j}; rb=runs{i+1,j};
        assert(isequal(ra.timeAds_s,rb.timeAds_s),...
            'Grid runs use different output times; interpolation needed.');
        tm=rb.timeAds_s(:)/60;
        ix=tm>=20 & tm<=80;
        yRMSE=sqrt(mean((ra.adsorption_yout_volpct(ix)-...
            rb.adsorption_yout_volpct(ix)).^2));
        row=(j-1)*(numberN-1)+i;
        changeRows(row,:)=[flowValues(j),Nlist(i),Nlist(i+1),...
            abs(a(3)-b(3)),rel(a(3),b(3)),yRMSE,...
            rel(a(8),b(8)),rel(a(10),b(10)),...
            abs(a(11)-b(11)),rel(a(12),b(12)),...
            rel(a(14),b(14)),rel(a(15),b(15)),rel(a(16),b(16))];
    end
end
changes=array2table(changeRows,'VariableNames',changeKeys);

fprintf('\nFULL-CYCLE NUMERICAL GRID SUMMARY\n');
disp(caseSummary(:,{'Case','N','CO2OutAt80_volpct','LateT5_min',...
    'MeanDP30to75_Pa','AdsNetCO2Retained_mol',...
    'LoadingRegenerated_mol_kg','HeatingEnergy_kJ'}));
fprintf('\nCONSECUTIVE GRID CHANGES (relative to finer grid)\n');
disp(changes);
fprintf('\nMAXIMUM CONSERVATION RESIDUALS\n');
disp(caseSummary(:,{'Case','N','MaxCO2Residual_mol',...
    'MaxTotalResidual_mol','MaxCpEnergyResidual_J'}));
fprintf(['LateT5 and LateT10 are POST-transient upward crossings.\n' ...
    'NaN: threshold not reached by end of adsorption.\n' ...
    'Judge convergence from 180-versus-360 changes; do not assume it.\n']);

% Plot late-stage outlet CO2 for each grid and flow.
f1=figure('Name','STEVE convergence: late CO2 and pressure','Color','w');
for j=1:2
    subplot(2,2,j);hold on;
    for i=1:numberN
        r=runs{i,j};t=r.timeAds_s/60;
        plot(t,r.adsorption_yout_volpct,'LineWidth',1.5);
    end
    p=runs{1,j}.parameters;
    yline(5*p.yCO2,'--','5% of inlet');
    xlim([20 80]);grid on;
    title(sprintf('%g SLPM: late adsorption CO2',flowValues(j)));
    xlabel('Adsorption time [min]');ylabel('CO2 [vol%]');
    legend([labels,{'5% inlet'}],'Location','best');
    subplot(2,2,2+j);hold on;
    for i=1:numberN
        r=runs{i,j};
        plot(r.timeAds_s/60,adsorption_dp(r),'LineWidth',1.5);
    end
    xlim([20 80]);grid on;
    title(sprintf('%g SLPM: packed-bed pressure drop',flowValues(j)));
    xlabel('Adsorption time [min]');ylabel('Pressure drop [Pa]');
    legend(labels,'Location','best');
end
saveas(f1,fullfile(outDir,'convergence_late_CO2_pressure.png'));

% Whole-cycle loading and regeneration wall temperature: full 160 minutes.
f2=figure('Name','STEVE convergence: regeneration','Color','w');
for j=1:2
    subplot(2,2,j);hold on;
    for i=1:numberN
        r=runs{i,j};N=r.parameters.N;
        plot(80+r.timeDes_s/60,...
            mean(r.desorption_states(:,2*N+1:3*N),2),'LineWidth',1.5);
    end
    xlim([80 160]);grid on;
    title(sprintf('%g SLPM: desorption loading',flowValues(j)));
    xlabel('Full cycle [min]');ylabel('CO2 loading [mol/kg]');
    legend(labels,'Location','best');
    subplot(2,2,2+j);hold on;
    for i=1:numberN
        r=runs{i,j};N=r.parameters.N;
        plot(80+r.timeDes_s/60,...
            mean(r.desorption_states(:,4*N+1:5*N),2)-273.15,...
            'LineWidth',1.5);
    end
    xlim([80 160]);grid on;
    title(sprintf('%g SLPM: desorption wall temperature',flowValues(j)));
    xlabel('Full cycle [min]');ylabel('Wall T [C]');
    legend(labels,'Location','best');
end
saveas(f2,fullfile(outDir,'convergence_regeneration.png'));

% Endpoint metric comparison across resolution.
f3=figure('Name','STEVE convergence: key endpoints','Color','w');
plots=[3,8,10,14];
Ynames={'80-min outlet CO2 [vol%]','Net CO2 retained [mol]',...
    'Mean pressure drop [Pa]','Regenerated loading [mol/kg]'};
for j=1:4
    subplot(2,2,j);hold on;
    for f=1:2
        yy=metricValues(f:2:end,plots(j));
        plot(Nlist,yy,'-o','LineWidth',1.6);
    end
    xlabel('Axial cell count N');ylabel(Ynames{j});grid on;
    title(Ynames{j});legend({'8 SLPM','6 SLPM'},'Location','best');
end
saveas(f3,fullfile(outDir,'convergence_endpoints.png'));

writetable(caseSummary,fullfile(outDir,'grid_full_cycle_summary.csv'));
writetable(changes,fullfile(outDir,'grid_to_grid_changes.csv'));
gridStudy=struct('gridSizes',Nlist,'flows_SLPM',flowValues,...
    'runs',{runs},'caseSummary',caseSummary,'changes',changes,...
    'output_folder',outDir,...
    'lateBreakthroughDefinition',...
    'First post-trough upward crossing of 5% or 10% of inlet CO2');
save(fullfile(outDir,'calibrated_grid_study.mat'),'gridStudy','-v7.3');
fprintf('Saved three figures, tables and MATLAB results to:\n%s\n',outDir);
fprintf('Grid verification complete: numerical checks passed; review convergence magnitudes.\n');
end

function tf=is_calibrated(r,N,flow)
tf=isstruct(r) && all(isfield(r,{'parameters','timeAds_s','timeDes_s'}));
if ~tf,return;end
p=r.parameters;
req={'N','Qstd','qMax','kLDF','dParticle','Qregen_total_W','Pdes'};
tf=all(isfield(p,req));
if ~tf,return;end
tf=(p.N==N) && abs(p.Qstd*60000-flow)<1e-8 && ...
    abs(p.qMax-5.952)<1e-12 && abs(p.kLDF-0.02)<1e-12 && ...
    abs(p.dParticle-1.184e-3)<1e-12 && ...
    abs(p.Qregen_total_W-23)<1e-12 && ...
    abs(p.Pdes-20*133.322368)<1e-4;
end

function tf=is_complete_result(r)
% Check that both entire 80-minute phases and the conservation-ledger
% arrays are present. A partially completed or interrupted solver run
% must never be mistaken for a valid cached result.
required={'adsorption_states','desorption_states','timeAds_s',...
    'timeDes_s','adsorption_yout_volpct','CO2_residual_ads_mol',...
    'CO2_residual_des_mol','total_residual_ads_mol',...
    'total_residual_des_mol','Cp_energy_residual_ads_J',...
    'Cp_energy_residual_des_J'};
tf=isstruct(r) && all(isfield(r,required));
if ~tf,return;end
p=r.parameters;
N=p.N;
tf=~isempty(r.timeAds_s) && ~isempty(r.timeDes_s) && ...
    abs(r.timeAds_s(end)-p.tAds)<1e-6 && ...
    abs(r.timeDes_s(end)-p.tDes)<1e-6 && ...
    size(r.adsorption_states,1)==numel(r.timeAds_s) && ...
    size(r.desorption_states,1)==numel(r.timeDes_s) && ...
    size(r.adsorption_states,2)==5*N+7 && ...
    size(r.desorption_states,2)==5*N+7 && ...
    numel(r.adsorption_yout_volpct)==numel(r.timeAds_s) && ...
    all(isfinite(r.adsorption_yout_volpct));
end

function [v,cpResidual]=extract_metrics(r)
p=r.parameters;N=p.N; base=5*N+2;
X=r.adsorption_states;XD=r.desorption_states;
t=r.timeAds_s(:)/60;
nin=p.nDotIn*p.yCO2*p.tAds;
nout=X(end,base-1);net=nin-nout;
qAds=mean(X(end,2*N+1:3*N));
qDes=mean(XD(end,2*N+1:3*N));
dp=adsorption_dp(r);
mid=t>=30 & t<=75;
maxCO2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
maxTot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
cpResidual=max(abs([r.Cp_energy_residual_ads_J(:);...
    r.Cp_energy_residual_des_J(:)]));
assert(nin>0 && net>=-1e-7,'Nonphysical integrated CO2 uptake.');
T80=mean(X(end,3*N+1:4*N))-273.15;
val5=steve_late_breakthrough(t,r.adsorption_yout_volpct,100*p.yCO2,0.05);
val10=steve_late_breakthrough(t,r.adsorption_yout_volpct,100*p.yCO2,0.10);
v=[N,p.Qstd*60000,r.adsorption_yout_volpct(end),val5,val10,...
    nin,nout,net,100*net/nin,mean(dp(mid)),T80,qAds,qDes,qAds-qDes,...
    XD(end,base-1),XD(end,base+4)/1000,maxCO2,maxTot];
end

function dp=adsorption_dp(r)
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

function d=rel(coarse,fine)
d=100*abs(coarse-fine)/max(abs(fine),1e-14);
end

function close_new_figures(figsBefore)
figsAfter=findall(0,'Type','figure');
for i=1:numel(figsAfter)
    if ~any(figsAfter(i)==figsBefore)
        close(figsAfter(i));
    end
end
end

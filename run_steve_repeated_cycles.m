function study = run_steve_repeated_cycles(N,nCycles,flowSLPM)
% RUN_STEVE_REPEATED_CYCLES  Calibrated STEVE cyclic-repeatability study.
%
% Quick numerical check (uses cached N=90 first cycle when available):
%   study = run_steve_repeated_cycles(90,4,8);
% Publication-resolution integrated-metric check:
%   study = run_steve_repeated_cycles(180,5,8);
% Reduced-flow check (optional):
%   study = run_steve_repeated_cycles(180,5,6);
%
% The FIRST cycle uses the existing calibrated 160-minute model result
% if available, or runs it once. For subsequent cycles, the full final
% desorption q, T and Tw profiles are retained. Low-pressure residual gas
% is mixed with newly introduced feed gas during idealized instantaneous
% repressurization to the adsorption Ergun pressure profile. No cycle
% resets the sorbent loading or temperatures to arbitrary baseline values.
%
% Adsorption and desorption use the EXISTING validated RHS functions.
% Desorption uses the accurate partitioned solver with original independent
% cumulative conservation accounting and unchanged acceptance thresholds.
%
% IMPORTANT PHYSICAL LIMITATION: Repressurization is an instantaneous
% boundary approximation (no valve/pump dynamics, purge, or compression
% heating). The Cp energy ledger is model-consistent, not a full first law.
% Cyclic repeatability means repeatability UNDER THESE ASSUMPTIONS.

if nargin<1 || isempty(N), N=90; end
if nargin<2 || isempty(nCycles), nCycles=4; end
if nargin<3 || isempty(flowSLPM), flowSLPM=8; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5});
validateattributes(nCycles,{'numeric'},{'scalar','integer','>=',2});
validateattributes(flowSLPM,{'numeric'},{'scalar','real','finite','positive'});

root=fileparts(mfilename('fullpath'));
chem=struct('qMax',5.952,'kLDF',0.020);
regenW=23;
flowToken=strrep(sprintf('%.3f',flowSLPM),'.','p');
outDir=fullfile(root,sprintf('results_repeated_cycles_N%d_flow%sSLPM',N,flowToken));
if ~exist(outDir,'dir'), mkdir(outDir); end

fprintf('\nSTEVE CALIBRATED REPEATED-CYCLE VERIFICATION\n');
fprintf('-----------------------------------------------------\n');
fprintf('N=%d, cycles=%d, flow=%.3f SLPM, 23 W max heating.\n',N,nCycles,flowSLPM);
fprintf('qMax=5.952, kLDF=0.020 s^-1, dHyd=1.184 mm, vacuum=20 Torr.\n');
fprintf('Each cycle: 80 min adsorption + 80 min desorption.\n');
fprintf('IMPORTANT: repressurization is idealized and instantaneous.\n');

% Read the original first cycle; reuse existing full-cycle result rather
% than rerunning the already finished grid-verification work.
runs=cell(nCycles,1);
[runs{1},firstSource]=first_cycle(N,flowSLPM,chem,regenW,root);
assert_cycle(runs{1},N,flowSLPM,chem,regenW);
assert_balances(runs{1},1);
fprintf('[1/%d] Using first cycle: %s\n',nCycles,firstSource);

% Resume correctly from cycle checkpoints, checking that each saved initial
% adsorption state matches the pressure/mixture state from the prior cycle.
for k=2:nCycles
    p=runs{k-1}.parameters;
    [xAds0,fill]=idealized_repressurization(runs{k-1},p);
    cpFile=fullfile(outDir,sprintf('cycle_%02d.mat',k));
    cached=false;
    if exist(cpFile,'file')==2
        try
            saved=load(cpFile,'r');
            rCandidate=saved.r;
            assert_cycle(rCandidate,N,flowSLPM,chem,regenW);
            xSaved=rCandidate.adsorption_states(1,1:5*N+2)';
            assert(max(abs(xSaved-xAds0))<1e-8, ...
                'Saved cycle initial state does not match previous cycle.');
            assert_balances(rCandidate,k);
            runs{k}=rCandidate;
            cached=true;
            fprintf('[%d/%d] Reusing verified checkpoint.\n',k,nCycles);
        catch ME
            warning('Cannot reuse %s: %s',cpFile,ME.message);
        end
    end
    if ~cached
        fprintf('[%d/%d] Solving adsorption and regeneration...\n',k,nCycles);
        r=solve_one_cycle(xAds0,p,fill,k);
        assert_cycle(r,N,flowSLPM,chem,regenW);
        assert_balances(r,k);
        save(cpFile,'r','-v7.3');
        runs{k}=r;
        fprintf('  Saved verified checkpoint: %s\n',cpFile);
    end
end

% Summary metrics are derived from the same spatial and temporal states
% used in the original solver; do not infer capture from mean loading alone.
rows=NaN(nCycles,16);
changeRows=NaN(nCycles-1,6);
for k=1:nCycles
    r=runs{k};p=r.parameters; base=5*N+2;
    a=r.adsorption_states; d=r.desorption_states;
    q0=mean(a(1,2*N+1:3*N));
    qa=mean(a(end,2*N+1:3*N));
    qd=mean(d(end,2*N+1:3*N));
    CO2in=p.nDotIn*p.yCO2*p.tAds;
    CO2out=a(end,base-1);
    if k==1, pressGas=NaN;pressCO2=NaN;
    else
        pressGas=r.repressurization.added_total_mol;
        pressCO2=r.repressurization.added_CO2_mol;
    end
    rows(k,:)=[k,q0,qa,qd,qa-qd,p.mSorbent*(qa-q0), ...
        CO2in-CO2out,r.adsorption_yout_volpct(end), ...
        d(end,base-1),d(end,base+4)/1e3, ...
        mean(a(1,3*N+1:4*N))-273.15, ...
        mean(a(end,3*N+1:4*N))-273.15, ...
        mean(d(end,3*N+1:4*N))-273.15, ...
        pressGas,pressCO2,max(abs([r.Cp_energy_residual_ads_J(:); ...
                                r.Cp_energy_residual_des_J(:)]))];
    if k>1
        prior=runs{k-1};
        prevD=prior.desorption_states(end,:);
        currD=d(end,:);
        qMaxDiff=max(abs(currD(2*N+1:3*N)-prevD(2*N+1:3*N)));
        bedTMaxDiff=max(abs(currD(3*N+1:4*N)-prevD(3*N+1:4*N)));
        wallTMaxDiff=max(abs(currD(4*N+1:5*N)-prevD(4*N+1:5*N)));
        yGasMaxDiff=max(abs(currD(N+1:2*N)-prevD(N+1:2*N)));
        yOutMaxDiff=max(abs(r.adsorption_yout_volpct(:)- ...
                             prior.adsorption_yout_volpct(:)));
        changeRows(k-1,:)=[k-1,k,qMaxDiff,bedTMaxDiff,wallTMaxDiff,yOutMaxDiff];
        fprintf('  Cycles %d->%d max final q change: %.5g mol/kg; bed T: %.5g K; outlet CO2 curve: %.5g vol%%.\n',...
            k-1,k,qMaxDiff,bedTMaxDiff,yOutMaxDiff);
        if yGasMaxDiff>0.1
            warning('Desorption gas mole fractions differ substantially between cycles %d and %d.',k-1,k);
        end
    end
end

colNames={'Cycle','Qstart_mol_kg','QafterAds_mol_kg',...
    'QafterDes_mol_kg','Qregenerated_mol_kg',...
    'SorbentAdsGain_mol','AdsNetGasCO2Retained_mol',...
    'YoutAt80_volpct','VacuumCO2Exhaust_mol','HeaterEnergy_kJ',...
    'StartBedT_C','BedT80_C','FinalBedT_C',...
    'RepressureAddedGas_mol','RepressureAddedCO2_mol','MaxCpEnergyResidual_J'};
cycleSummary=array2table(rows,'VariableNames',colNames);
changeNames={'PreviousCycle','CurrentCycle','MaxEndQChange_mol_kg',...
    'MaxEndBedTChange_K','MaxEndWallTChange_K','MaxYoutCurveChange_volpct'};
cycleChanges=array2table(changeRows,'VariableNames',changeNames);

fprintf('\nREPEATED-CYCLE RESULTS\n');
disp(cycleSummary(:,{'Cycle','Qstart_mol_kg','QafterAds_mol_kg',...
    'QafterDes_mol_kg','YoutAt80_volpct','VacuumCO2Exhaust_mol','HeaterEnergy_kJ'}));
fprintf('\nCYCLE-TO-CYCLE DIFFERENCES\n');
disp(cycleChanges);
fprintf(['No arbitrary repeatability threshold is automatically claimed.\n' ...
    'Assess full field/curve differences and physical limitations.\n']);

writetable(cycleSummary,fullfile(outDir,'repeated_cycle_summary.csv'));
writetable(cycleChanges,fullfile(outDir,'repeated_cycle_changes.csv'));
make_figures(runs,cycleSummary,outDir);
study=struct('runs',{runs},'summary',cycleSummary,'changes',cycleChanges,...
    'output_folder',outDir,'N',N,'flow_SLPM',flowSLPM,...
    'first_cycle_source',firstSource,'assumptions', ...
    ['Idealized instant repressurization with retained desorption gas ',...
    'mixed with inlet gas at local bed T; q, T, Tw carried forward; ',...
    'no explicit purge, valve dynamics, compressor work, or full first law.']);
save(fullfile(outDir,'repeated_cycle_study.mat'),'study','-v7.3');
fprintf('Saved repeated-cycle plots and tables to:\n%s\n',outDir);
end

function [r,source]=first_cycle(N,flow,chem,regenW,root)
pt=strrep(sprintf('%.3f',regenW),'.','p');
qt=strrep(sprintf('%.5f',chem.qMax),'.','p');
kt=strrep(sprintf('%.5f',chem.kLDF),'.','p');
ft=strrep(sprintf('%.3f',flow),'.','p');
name=sprintf('results_full_cycle_%sW_N%d_qMax%s_k%s_flow%sSLPM',...
    pt,N,qt,kt,ft);
for s={'','_fastQ'}
    candidate=fullfile(root,[name,s{1}],'integrated_full_cycle_results.mat');
    if exist(candidate,'file')==2
        try
            x=load(candidate,'results');
            assert_cycle(x.results,N,flow,chem,regenW);
            assert_balances(x.results,1);
            r=x.results;
            source=candidate;
            return
        catch ME
            warning('Ignoring mismatched/incomplete first-cycle file: %s',ME.message);
        end
    end
end
fprintf('No verified cached first cycle found; computing it now.\n');
oldFigs=findall(0,'Type','figure');
r=run_steve_integrated_full_cycle(N,regenW,chem,flow,N>=360);
newFigs=setdiff(findall(0,'Type','figure'),oldFigs);
if ~isempty(newFigs),close(newFigs);end
source=r.output_folder;
end

function [x0,fill]=idealized_repressurization(prior,p)
N=p.N;
endDes=prior.desorption_states(end,1:5*N)';
Pold=endDes(1:N)*p.Pscale;
yold=endDes(N+1:2*N);
q=endDes(2*N+1:3*N);
T=endDes(3*N+1:4*N);
Tw=endDes(4*N+1:5*N);

% Reuse EXACTLY the same initialization Ergun pressure-profile formula as
% setup_full_cycle in run_steve_integrated_full_cycle.m.
Ptarget=zeros(N,1); pr=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T(i),p);
    a=p.Kvisc*mu/p.A;b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T(i)*(a*p.nDotIn+b*p.nDotIn^2);
    Ptarget(i)=sqrt(pr^2+K*p.dz);
    pr=sqrt(Ptarget(i)^2+K*p.dz);
end
oldGas=p.VgasCell.*Pold./(p.R.*T);
newGas=p.VgasCell.*Ptarget./(p.R.*T);
added=newGas-oldGas;
assert(all(added>-1e-12), ...
    'Repressurization would remove gas; inspect phase boundary conditions.');
assert(all(newGas>0));
added=max(added,0);

% The retained low-pressure CO2 is conserved and mixed with the new feed
% gas. Assuming all added gas is locally equilibrated to existing bed T.
ynew=(oldGas.*yold+added*p.yCO2)./newGas;
assert(all(isfinite(ynew)) && all(ynew>=-1e-8) && all(ynew<=1+1e-8));
x0=[Ptarget/p.Pscale;ynew;q;T;Tw;0;0];
fill=struct('added_total_mol',sum(added),...
    'added_CO2_mol',sum(added)*p.yCO2,...
    'retained_CO2_mol',sum(oldGas.*yold),...
    'old_mean_pressure_kPa',mean(Pold)/1000,...
    'new_mean_pressure_kPa',mean(Ptarget)/1000,...
    'assumption','Instant local mixing of inlet gas with retained vacuum gas, fixed q/T/Tw.');
end

function r=solve_one_cycle(xAds0,p,fill,cycleNumber)
N=p.N;base=5*N+2;
assert(numel(xAds0)==base);
% Original adsorption ODE, parameters, integration grid, and JPattern.
J=blkdiag(steve_integrated_jpattern(N),sparse(5,5));
J(base+(1:5),1:5*N)=1;
opts=odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15,'JPattern',J);
tA=(0:30:p.tAds)';
tic;
[tA,xA]=ode15s(@(t,x)steve_integrated_energy_audit_rhs(t,x,p),...
    tA,[xAds0;zeros(5,1)],opts);
adsRuntime=toc;

[xD0,vent]=steve_full_cycle_switch(xA(end,1:base)',p);
pDes=p;
pDes.includeHeatOfAdsorption=p.includeDesorptionHeat;
pDes.Q_extern_bed=0;
tD=(0:30:p.tDes)';
tic;
[tD,xD]=steve_fast_desorption_solve(xD0,pDes,tD,opts);
desRuntime=toc;

yout=zeros(size(tA));
for it=1:numel(tA)
    [~,dA]=steve_integrated_adsorption_rhs(tA(it),xA(it,1:base)',p);
    if dA.F(end)<=0
        yout(it)=NaN;
    else
        yout(it)=100*dA.Fco2(end)/dA.F(end);
    end
end

% Original mass/energy ledger, reproduced exactly but reset relative to
% THIS cycle's post-repressurization initial inventory.
[na,ca,ea]=inventories(xA,p);
[nd,cd,ed]=inventories(xD,p);
co2A=ca-ca(1)+xA(:,base-1)-p.nDotIn*p.yCO2*tA;
totA=na-na(1)+xA(:,base)-p.nDotIn*tA;
co2D=cd-ca(1)+xA(end,base-1)+vent.CO2_mol+...
    xD(:,base-1)-p.nDotIn*p.yCO2*p.tAds;
totD=nd-na(1)+xA(end,base)+vent.total_mol+...
    xD(:,base)-p.nDotIn*p.tAds;
budgetA=xA(:,base+1)-xA(:,base+2)+xA(:,base+3)+...
       xA(:,base+4)-xA(:,base+5);
budgetD=xD(:,base+1)-xD(:,base+2)+xD(:,base+3)+...
       xD(:,base+4)-xD(:,base+5);
energyA=ea-ea(1)-budgetA;
energyD=ed-ea(1)-budgetA(end)+vent.gas_sensible_J-budgetD;

r=struct('timeAds_s',tA,'timeDes_s',tD,...
    'adsorption_states',xA,'desorption_states',xD,...
    'adsorption_yout_volpct',yout,'vacuum_vent',vent,...
    'CO2_residual_ads_mol',co2A,'CO2_residual_des_mol',co2D,...
    'total_residual_ads_mol',totA,'total_residual_des_mol',totD,...
    'Cp_energy_residual_ads_J',energyA,'Cp_energy_residual_des_J',energyD,...
    'parameters',p,'repressurization',fill,'cycle_index',cycleNumber,...
    'ads_runtime_s',adsRuntime,'des_runtime_s',desRuntime,...
    'partitioned_desorption',true);
fprintf('  Cycle %d: initial/ads/des q = %.5f / %.5f / %.5f mol/kg; CO2out@80 = %.5f vol%%.\n',...
    cycleNumber,mean(xA(1,2*N+1:3*N)),mean(xA(end,2*N+1:3*N)),...
    mean(xD(end,2*N+1:3*N)),yout(end));
fprintf('  CO2 residual %.3e mol; Cp energy residual %.3e J.\n',...
    max(abs([co2A;co2D])),max(abs([energyA;energyD])));
fprintf('  Adsorption / desorption runtime: %.2f / %.2f s.\n',adsRuntime,desRuntime);
end

function [total,CO2,E]=inventories(x,p)
N=p.N;
P=x(:,1:N)*p.Pscale;
y=x(:,N+1:2*N);
q=x(:,2*N+1:3*N);
T=x(:,3*N+1:4*N);
Tw=x(:,4*N+1:5*N);
ng=p.VgasCell.*P./(p.R.*T);
total=sum(ng,2)+p.mCell*sum(q,2);
CO2=sum(ng.*y,2)+p.mCell*sum(q,2);
wallCap=p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
E=sum(ng.*(p.MWgas*p.Cp_g).*(T-p.T_ambient),2)+...
  p.mCell*p.Cp_z*sum(T-p.T_ambient,2)+...
  wallCap*sum(Tw-p.T_ambient,2);
end

function assert_cycle(r,N,flow,chem,power)
assert(isstruct(r) && isfield(r,'parameters') && ...
    isfield(r,'adsorption_states') && isfield(r,'desorption_states'),...
    'Cycle result structure is incomplete.');
p=r.parameters;
assert(p.N==N && abs(p.qMax-chem.qMax)<1e-9 && ...
    abs(p.kLDF-chem.kLDF)<1e-12 && ...
    abs(p.dParticle-1.184e-3)<1e-12 && ...
    abs(p.Qregen_total_W-power)<1e-10 && ...
    abs(p.Qstd*60*1000-flow)<1e-7, ...
    'Cycle result parameter mismatch.');
assert(size(r.adsorption_states,2)==5*N+7 && ...
    size(r.desorption_states,2)==5*N+7 && ...
    r.timeAds_s(1)==0 && r.timeDes_s(1)==0 && ...
    abs(r.timeAds_s(end)-p.tAds)<1e-9 && ...
    abs(r.timeDes_s(end)-p.tDes)<1e-9, ...
    'Cycle result state/time dimension mismatch.');
assert(all(isfinite(r.adsorption_states(:))) && ...
    all(isfinite(r.desorption_states(:))), ...
    'Nonfinite state detected.');
end

function assert_balances(r,k)
c=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
t=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
e=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
assert(isfinite(c) && isfinite(t) && isfinite(e) && ...
    c<1e-7 && t<1e-7 && e<1e-3, ...
    'Cycle %d failed conserved-state checks: CO2 %.4g mol; total %.4g mol; Cp energy %.4g J.',...
    k,c,t,e);
fprintf('  Cycle %d conservation PASSED (CO2 %.2e mol; total %.2e mol; Cp energy %.2e J).\n',k,c,t,e);
end

function make_figures(runs,summary,outDir)
nCycles=numel(runs);
fig=figure('Name','STEVE repeated-cycle verification','Color','w');
subplot(2,2,1);hold on;
for k=1:nCycles
    plot(runs{k}.timeAds_s/60,runs{k}.adsorption_yout_volpct,'LineWidth',1.2);
end
grid on;xlabel('Adsorption minutes');ylabel('Outlet CO2 [vol%]');
title('Outlet CO2: each adsorption cycle');
legend(arrayfun(@(k)sprintf('Cycle %d',k),1:nCycles,'UniformOutput',false),...
    'Location','best');
subplot(2,2,2);hold on;
for k=1:nCycles
    r=runs{k};N=r.parameters.N;
    t=(k-1)*160+r.timeAds_s/60;
    plot(t,mean(r.adsorption_states(:,2*N+1:3*N),2),'LineWidth',1.2);
    t=k*160-80+r.timeDes_s/60;
    plot(t,mean(r.desorption_states(:,2*N+1:3*N),2),'LineWidth',1.2);
end
grid on;xlabel('Elapsed time [min]');ylabel('Mean q [mol/kg]');
title('Continuous repeated adsorption / regeneration');
subplot(2,2,3);hold on;
for k=1:nCycles
    r=runs{k};N=r.parameters.N;
    t=(k-1)*160+r.timeAds_s/60;
    plot(t,mean(r.adsorption_states(:,3*N+1:4*N),2)-273.15,'LineWidth',1.2);
    t=k*160-80+r.timeDes_s/60;
    plot(t,mean(r.desorption_states(:,3*N+1:4*N),2)-273.15,'LineWidth',1.2);
end
grid on;xlabel('Elapsed time [min]');ylabel('Mean bed T [C]');
title('Thermal cycling');
subplot(2,2,4);hold on;
plot(summary.Cycle,summary.QafterAds_mol_kg,'o-','LineWidth',1.5);
plot(summary.Cycle,summary.QafterDes_mol_kg,'o-','LineWidth',1.5);
grid on;xlabel('Cycle');ylabel('Mean sorbent q [mol/kg]');
title('Adsorption and regeneration endpoints');
legend('Adsorption end','Desorption end','Location','best');
saveas(fig,fullfile(outDir,'repeated_cycles_overview.png'));
close(fig);
end

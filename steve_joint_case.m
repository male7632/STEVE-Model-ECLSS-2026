function [row,ycurve,fileUsed] = steve_joint_case(N,flow,vals,caseID,obs)
% STEVE_JOINT_CASE  Verified case execution / reuse / experimental scoring.
% Internal helper for the joint screening and confirmation drivers.
% Does NOT change the equations in steve_sensitivity_full_cycle.m.
root=fileparts(mfilename('fullpath'));
flowToken=strrep(sprintf('%.3f',flow),'.','p');
workerDir=fullfile(root,sprintf('results_parameter_sensitivity_N%d_flow%sSLPM',N,flowToken));
workerFile=fullfile(workerDir,caseID,'integrated_full_cycle_results.mat');
r=[];fileUsed='';
base=[5.952,0.020,1.184e-3,23];
isBase=all(abs((vals-base)./base)<1e-12);
if isBase
    % Original verified full-cycle result is preferred, avoiding a new solve.
    stem=sprintf('results_full_cycle_23p000W_N%d_qMax5p95200_k0p02000_flow%sSLPM',N,flowToken);
    paths={fullfile(root,stem,'integrated_full_cycle_results.mat'), ...
        fullfile(root,[stem '_fastQ'],'integrated_full_cycle_results.mat')};
    for k=1:numel(paths)
        if exist(paths{k},'file')~=2,continue;end
        tmp=load(paths{k},'results');
        try
            verify_run(tmp.results,N,flow,vals);
            r=tmp.results;fileUsed=paths{k};break;
        catch ME
            warning('Cannot reuse original baseline: %s',ME.message);
        end
    end
end
if isempty(r) && exist(workerFile,'file')==2
    tmp=load(workerFile,'results');
    % If an existing checkpoint doesn't match this design, stop rather
    % than allowing an old result to be mistaken for a fresh sample.
    verify_run(tmp.results,N,flow,vals);
    r=tmp.results;fileUsed=workerFile;
end
if isempty(r)
    fprintf('  Solving %s: qMax %.5f, k %.5f, dHyd %.4f mm, heat %.3f W\n',...
        caseID,vals(1),vals(2),1e3*vals(3),vals(4));
    before=findall(0,'Type','figure');
    try
        r=steve_sensitivity_full_cycle(N,vals(4),...
            struct('qMax',vals(1),'kLDF',vals(2)),flow,vals(3),caseID);
    catch ME
        close_extra_figures(before);
        rethrow(ME);
    end
    close_extra_figures(before);
    verify_run(r,N,flow,vals);
    fileUsed=workerFile;
else
    fprintf('  Reusing verified %s\n',fileUsed);
end

p=r.parameters; a=r.adsorption_states;d=r.desorption_states;
t=r.timeAds_s(:)/60;
ycurve=r.adsorption_yout_volpct(:);
assert(numel(t)==numel(ycurve),'Adsorption outlet length differs from time vector.');
assert(all(isfinite(ycurve)),'Nonfinite outlet CO2 in case %s.',caseID);
idx=5*N+2;
co2In=p.nDotIn*p.yCO2*p.tAds;
net=co2In-a(end,idx-1);
assert(co2In>0 && net>=-1e-8,'Unexpected net adsorption CO2 inventory.');
qAds=mean(a(end,2*N+1:3*N));
qDes=mean(d(end,2*N+1:3*N));
dp=calc_pressure(r);
win=t>=30 & t<=75;
meanDP=mean(dp(win));
wallT=mean(d(:,4*N+1:5*N),2)-273.15;
tD=r.timeDes_s(:)/60;
i=find(wallT(1:end-1)<150 & wallT(2:end)>=150,1,'first');
wall150=NaN;
if ~isempty(i)
    wall150=tD(i)+(150-wallT(i))*(tD(i+1)-tD(i))/(wallT(i+1)-wallT(i));
end
CO2max=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
Totmax=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
Emax=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));

% Jan 20 data informed parameter calibration: in-sample diagnostic only.
y20=interp1(t,ycurve,obs.jan20.time_min,'linear',NaN);
dp20=interp1(t,dp,obs.jan20.time_min,'linear',NaN);
[rm20mid,rm20late,w20]=score_co2(obs.jan20.time_min,y20,...
    obs.jan20.CO2_out_volpct);
rmdp20=score_dp(obs.jan20.time_min,dp20,obs.jan20.bed_dP_Pa);

% Jan 22 cycles 2--7: independent day, but inputs NOT condition-matched.
holdCo2=NaN(6,1);holdDP=NaN(6,1);
for cyc=2:7
    rc=obs.jan22(obs.jan22.cycle==cyc,:);
    ym=interp1(t,ycurve,rc.time_min,'linear',NaN);
    dpm=interp1(t,dp,rc.time_min,'linear',NaN);
    [~,~,holdCo2(cyc-1)]=score_co2(rc.time_min,ym,rc.CO2_downstream_volpct);
    holdDP(cyc-1)=score_dp(rc.time_min,dpm,rc.bed_dP_Pa);
end

row=[vals(1),vals(2),vals(3)*1e3,vals(4),ycurve(end),...
     net,100*net/co2In,meanDP,qAds,qDes,qAds-qDes,...
     d(end,idx-1),d(end,idx+4)/1000,wall150,...
     rm20mid,rm20late,w20,rmdp20,mean(holdCo2),mean(holdDP),...
     CO2max,Totmax,Emax];
end

function verify_run(r,N,flow,vals)
assert(isstruct(r) && isfield(r,'parameters') &&...
    isfield(r,'adsorption_states') && isfield(r,'desorption_states'),...
    'Saved result incomplete.');
p=r.parameters;
assert(p.N==N && abs(p.Qstd*60000-flow)<1e-7,'Saved N/flow mismatch.');
assert(abs(p.qMax-vals(1))<1e-9 && ...
    abs(p.kLDF-vals(2))<1e-11 &&...
    abs(p.dParticle-vals(3))<1e-12 &&...
    abs(p.Qregen_total_W-vals(4))<1e-8,...
    'Saved parameter vector does not match the joint sample.');
assert(abs(p.Pdes-20*133.322368)<1e-3 &&...
    ~p.includeHeatOfAdsorption && ~p.includeDesorptionHeat,...
    'Vacuum or heat-of-sorption settings differ from calibrated baseline.');
assert(size(r.adsorption_states,2)==5*N+7 &&...
    size(r.desorption_states,2)==5*N+7,...
    'Unexpected number of solver state variables.');
assert(abs(r.timeAds_s(end)-p.tAds)<1e-6 && ...
    abs(r.timeDes_s(end)-p.tDes)<1e-6,'Incomplete cycle.');
req={'CO2_residual_ads_mol','CO2_residual_des_mol',...
     'total_residual_ads_mol','total_residual_des_mol',...
     'Cp_energy_residual_ads_J','Cp_energy_residual_des_J'};
assert(all(isfield(r,req)),'Saved result has no conservation audit.');
co2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
tot=max(abs([r.total_residual_ads_mol(:);r.total_residual_des_mol(:)]));
eng=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
assert(isfinite(co2) && isfinite(tot) && isfinite(eng) &&...
    co2<1e-7 && tot<1e-7 && eng<1e-3,...
    'Mass or approximate energy residual exceeded original tolerances.');
end

function dp=calc_pressure(r)
p=r.parameters;N=p.N;
P=r.adsorption_states(:,1:N)*p.Pscale;
T=r.adsorption_states(:,3*N+1:4*N);
dp=zeros(size(P,1),1);
for k=1:size(P,1)
    mu=steve_gas_viscosity(T(k,1),p);
    A=p.Kvisc*mu/p.A;
    B=p.Kinert*p.MWgas/(p.A^2);
    K=p.R*T(k,1)*(A*p.nDotIn+B*p.nDotIn^2);
    Pin=sqrt(P(k,1)^2+K*p.dz);
    dp(k)=Pin-p.Pout_ads;
end
end

function [mid,late,weighted]=score_co2(t,pred,measured)
t=t(:);pred=pred(:);measured=measured(:);
e=pred-measured;
midmask=t>=20 & t<=75 & isfinite(e);
latemask=t>=55 & t<=80 & isfinite(e);
assert(nnz(midmask)>=25 && nnz(latemask)>=15,'Incomplete measured CO2 time range.');
mid=sqrt(mean(e(midmask).^2));late=sqrt(mean(e(latemask).^2));
weighted=sqrt(0.4*mid^2+0.6*late^2);
end

function rmse=score_dp(t,pred,measured)
t=t(:);pred=pred(:);measured=measured(:);
e=pred-measured;
mask=t>=30 & t<=75 & isfinite(e);
assert(nnz(mask)>=25,'Incomplete measured pressure time range.');
rmse=sqrt(mean(e(mask).^2));
end

function close_extra_figures(before)
after=findall(0,'Type','figure');
for k=1:numel(after)
    if ~any(after(k)==before),close(after(k));end
end
end

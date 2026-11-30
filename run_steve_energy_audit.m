function audit = run_steve_energy_audit(N, includeHeatOfAdsorption)
% RUN_STEVE_ENERGY_AUDIT  Integrated STEVE adsorption energy audit.
%
%   audit = run_steve_energy_audit(160);
%   audit = run_steve_energy_audit(320);
%   audit = run_steve_energy_audit(160,true); % optional adsorption-heat test
%
% Re-integrates the same mass/momentum/thermal ODE with five additional
% cumulative energy meters to avoid inaccurate quadrature of 30-s outputs.
% Does NOT establish a full thermodynamic first-law model. It verifies the
% implemented Cp-based sensible energy approximation; see README.
if nargin < 1 || isempty(N), N=160; end
if nargin < 2 || isempty(includeHeatOfAdsorption)
    includeHeatOfAdsorption=false;
end
validateattributes(N,{'numeric'},{'scalar','integer','>=',5},mfilename,'N');
includeHeatOfAdsorption=logical(includeHeatOfAdsorption);
folder=fileparts(mfilename('fullpath'));
data=readtable(fullfile(folder,'steve_cycle3_measured_1min.csv'));
[p,x0]=setup_audit_model(N,data,includeHeatOfAdsorption);

base=5*N+2;
z0=[x0;zeros(5,1)];
% Dense dependence of each energy meter on neighboring state variables
% across all cells; original state sparsity otherwise stays unchanged.
J=blkdiag(steve_integrated_jpattern(N),sparse(5,5));
J(base+(1:5),1:(5*N))=1;
opts=odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',10,...
            'JPattern',J);
tGrid=(0:15:p.tAds)'; % denser sampled output, integrators solve adaptively
fprintf('\nSTEVE MODEL-CONSISTENT ENERGY AUDIT\n');
fprintf('---------------------------------------------------\n');
fprintf('N=%d, adsorption only, heat of adsorption: %s\n', ...
    N,mat2str(includeHeatOfAdsorption));
tic;
[t,z]=ode15s(@(tt,zz)steve_integrated_energy_audit_rhs(tt,zz,p),...
             tGrid,z0,opts);
runtime=toc;
nt=numel(t);

E=zeros(nt,1); Egas=E; Ezeo=E; Ewall=E;
instResidual=E; faceIdentity=E;
rate=zeros(nt,5);
for j=1:nt
    b=steve_energy_budget_terms(z(j,1:base)',p);
    E(j)=b.Estore_J;
    Egas(j)=b.gas_J; Ezeo(j)=b.zeolite_J; Ewall(j)=b.wall_J;
    rate(j,:)=[b.boundary_W,b.adsTransfer_W,b.sorptionHeat_W,...
               b.external_W,b.loss_W];
    instResidual(j)=b.local_eq_identity_W;
    faceIdentity(j)=b.ledger_identity_W;
end

Eboundary=z(:,base+1);
EadsTransfer=z(:,base+2);
Esorption=z(:,base+3);
Eexternal=z(:,base+4);
Eloss=z(:,base+5);
Ebudget=Eboundary-EadsTransfer+Esorption+Eexternal-Eloss;
DeltaE=E-E(1);
residual=DeltaE-Ebudget;
scaleJ=max(1,max(abs(DeltaE))+max(abs(Ebudget)));
maxAbs=max(abs(residual));
relative=maxAbs/scaleJ;

fprintf('Change in model sensible energy:       %12.5f J\n',DeltaE(end));
fprintf('Net boundary sensible enthalpy:        %12.5f J\n',Eboundary(end));
fprintf('Gas-to-sorbent transfer correction:    %12.5f J\n',EadsTransfer(end));
fprintf('Adsorption-heat input:                 %12.5f J\n',Esorption(end));
fprintf('External heating:                      %12.5f J\n',Eexternal(end));
fprintf('External wall heat loss:               %12.5f J\n',Eloss(end));
fprintf('Energy ledger predicted change:        %12.5f J\n',Ebudget(end));
fprintf('Final energy residual:                 %12.3e J\n',residual(end));
fprintf('Maximum absolute energy residual:      %12.3e J\n',maxAbs);
fprintf('Max residual / budget scale:           %12.3e\n',relative);
fprintf('Max cell thermal RHS identity error:   %12.3e W\n',max(abs(instResidual)));
fprintf('Max boundary/mixing identity error:    %12.3e W\n',max(abs(faceIdentity)));
fprintf('Runtime: %.2f s\n',runtime);
fprintf('NOTE: verifies Cp-based sensible energy model, NOT full first law.\n');

outDir=fullfile(folder,'results_energy_audit');
if ~exist(outDir,'dir'),mkdir(outDir); end

figure('Name','STEVE energy storage and transport','Color','w');
subplot(2,1,1);hold on;
plot(t/60,DeltaE,'LineWidth',1.8,'DisplayName','Actual storage change');
plot(t/60,Ebudget,'--','LineWidth',1.4,'DisplayName','Integrated energy ledger');
xlabel('Adsorption time [min]');ylabel('Energy change [J]');
title('Energy stored in gas + zeolite + wall');grid on;legend('Location','best');
subplot(2,1,2);hold on;
plot(t/60,Egas-Egas(1),'DisplayName','Gas');
plot(t/60,Ezeo-Ezeo(1),'DisplayName','Zeolite');
plot(t/60,Ewall-Ewall(1),'DisplayName','Wall');
xlabel('Adsorption time [min]');ylabel('Energy change [J]');
title('Storage contributions');grid on;legend('Location','best');
saveas(gcf,fullfile(outDir,'energy_storage_vs_ledger.png'));

figure('Name','STEVE energy sources and conservation residual','Color','w');
subplot(2,1,1);hold on;
plot(t/60,rate(:,1),'DisplayName','Boundary sensible enthalpy');
plot(t/60,-rate(:,2),'DisplayName','Gas-to-sorbent correction');
plot(t/60,rate(:,3),'DisplayName','Adsorption heat');
plot(t/60,-rate(:,5),'DisplayName','External heat loss');
plot(t/60,rate(:,1)-rate(:,2)+rate(:,3)+rate(:,4)-rate(:,5),...
    'k','LineWidth',1.5,'DisplayName','Net sensible power');
xlabel('Adsorption time [min]');ylabel('Power [W]');
title('External and phase-transfer energy terms');grid on;
legend('Location','best');
subplot(2,1,2);
plot(t/60,residual,'LineWidth',1.4);hold on;
yline(0,':');grid on;
xlabel('Adsorption time [min]');ylabel('Energy residual [J]');
title('Cumulative Cp-based sensible-energy conservation');
saveas(gcf,fullfile(outDir,'energy_rates_and_residual.png'));

figure('Name','STEVE energy numerical checks','Color','w');
subplot(2,1,1);plot(t/60,instResidual);grid on;
xlabel('Time [min]');ylabel('Residual [W]');
title('Cellwise thermal-equation identity (summed)');
subplot(2,1,2);plot(t/60,faceIdentity);grid on;
xlabel('Time [min]');ylabel('Residual [W]');
title('Boundary-flux vs cell-mixing identity');
saveas(gcf,fullfile(outDir,'energy_algebraic_checks.png'));

summaryTable=table(N,includeHeatOfAdsorption,DeltaE(end),...
    Eboundary(end),EadsTransfer(end),Esorption(end),...
    Eexternal(end),Eloss(end),maxAbs,relative,runtime,...
    'VariableNames',{'N','adsorption_heat_on','change_stored_J',...
    'net_boundary_J','adsorbate_sensible_transfer_J',...
    'adsorption_heat_J','external_heating_J','wall_loss_J',...
    'max_residual_J','relative_residual','runtime_s'});
writetable(summaryTable,fullfile(outDir,'energy_audit_summary.csv'));
trace=table(t/60,DeltaE,Ebudget,residual,Egas-Egas(1),...
    Ezeo-Ezeo(1),Ewall-Ewall(1),Eboundary,EadsTransfer,Esorption,...
    'VariableNames',{'time_min','delta_storage_J','budget_J',...
    'residual_J','gas_storage_change_J','zeolite_storage_change_J',...
    'wall_storage_change_J','boundary_integral_J',...
    'adsorbate_sensible_integral_J','adsorption_heat_integral_J'});
writetable(trace,fullfile(outDir,'energy_audit_time_history.csv'));
audit=struct('time_s',t,'residual_J',residual,'storage_J',E,...
    'budget_J',Ebudget,'summary',summaryTable,'trace',trace,...
    'parameters',p,'output_folder',outDir);
save(fullfile(outDir,'energy_audit_results.mat'),'audit','-v7');
fprintf('Saved audit figures, CSV and MATLAB data in:\n%s\n',outDir);
end

function [p,x0]=setup_audit_model(N,data,heatOn)
% Exact physical/trial settings from prior integrated convergence study.
p=steve_parameters();
p.N=N; p.dz=p.L/N; p.mCell=p.mSorbent/N; p.VgasCell=p.Vvoid/N;
p.kLDF=0.020;
p.dParticle=1.184e-3;
p.Kvisc=150*(1-p.epsilon)^2/(p.epsilon^3*p.dParticle^2);
p.Kinert=1.75*(1-p.epsilon)/(p.epsilon^3*p.dParticle);
p.tempDependentViscosity=true;
win=data.time_min>=20 & data.time_min<=75;
p.Pout_ads=1000*median(data.Pout_abs_kPa(win),'omitnan');
p.yCO2=median(data.CO2_in_volpct(win),'omitnan')/100;
p.Qstd=median(data.flow_in_SLPM(win),'omitnan')*1e-3/60;
p.nDotIn=p.Pstd*p.Qstd/(p.R*p.Tstd);

p.t_wall=0.0012446;
p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920; p.Cp_g=1010.6;
p.k_eff=0.50; p.h_int=45; p.h_ext=0;
p.k_wall=16; p.rho_wall=7900; p.Cp_wall=500;
p.T_feed=294; p.T_backflow=294; p.T_ambient=294;
p.includeHeatOfAdsorption=heatOn;
p.heatAdsorption_J_mol=36000;
p.Q_extern_bed=0;
p.zTC=[0.1651;0.2540;0.3429];

z=((1:N)'-0.5)*p.dz;
TwTC0=[data.TC2_C(1);data.TC3_C(1);data.TC4_C(1)]+273.15;
Tw0=interp1(p.zTC,TwTC0,z,'linear','extrap');
T0=Tw0;
P0=zeros(N,1); P_right=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T0(i),p);
    a=p.Kvisc*mu/p.A; b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T0(i)*(a*p.nDotIn+b*p.nDotIn^2);
    P0(i)=sqrt(P_right^2+K*p.dz);
    P_right=sqrt(P0(i)^2+K*p.dz);
end
q0=0.03722*ones(N,1);
x0=[P0/p.Pscale;zeros(N,1);q0;T0;Tw0;0;0];
end

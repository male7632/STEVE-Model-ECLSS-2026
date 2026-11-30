function report = test_steve_integrated_grid_convergence(include320)
% TEST_STEVE_INTEGRATED_GRID_CONVERGENCE
% Grid convergence of the *fully coupled* adsorption model (mass, momentum,
% sorbent+gas energy, wall energy). Reuses the unchanged verified RHS files.
%
% Run in MATLAB:
%   report = test_steve_integrated_grid_convergence;       % N=40,80,160
%   report = test_steve_integrated_grid_convergence(true);  % + N=320
%
% IMPORTANT:
%  * This is an adsorption-only model; it does not solve desorption.
%  * Thermal parameters, TC mapping, and LDF coefficient remain provisional.
%  * The fitted Ergun diameter came from cycle 3; pressure error here is
%    NOT an independent validation score.
%  * Early outlet CO2 at a hot-bed switch is NOT conventional breakthrough.
%
if nargin < 1 || isempty(include320), include320 = false; end
validateattributes(include320, {'logical','numeric'}, {'scalar'}, mfilename, 'include320');
include320 = logical(include320);

folder = fileparts(mfilename('fullpath'));
expData = readtable(fullfile(folder,'steve_cycle3_measured_1min.csv'));
Nlist = [40 80 160];
if include320, Nlist(end+1)=320; end
nCases = numel(Nlist);
cases = cell(nCases,1);

% Use a common output time grid so that all curves compare point by point.
tGrid = (0:30:4800)'; % seconds, 0-80 min at 30 s intervals
fprintf('\nSTEVE INTEGRATED ADSORPTION GRID CONVERGENCE\n');
fprintf('--------------------------------------------------------------\n');
fprintf('Coupled: CO2 mass + total gas + Ergun + bed/wall energy\n');
fprintf('N values: %s\n',mat2str(Nlist));
fprintf('Trial kLDF = 0.020 1/s; calibrated EFFECTIVE dHyd = 1.184 mm\n');

for run = 1:nCases
    N = Nlist(run);
    p = setup_integrated_parameters(N,expData);
    x0 = setup_integrated_initial_state(p,expData);
    opts = odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15, ...
        'JPattern',steve_integrated_jpattern(N));
    tic;
    [t,x] = ode15s(@(tt,xx) steve_integrated_adsorption_rhs(tt,xx,p), ...
        tGrid,x0,opts);
    runtime = toc;
    cases{run} = summarize_integrated_case(t,x,p,expData,runtime);
    c = cases{run};
    fprintf('N=%3d | out80=%.5f vol%% | late t10=%.2f min | ', ...
        N,c.yOut(end),c.t10late_min);
    fprintf('CO2 RMSE=%.5f vol%% | dP RMSE=%.1f Pa | ', ...
        c.rmseCO2,c.rmseDP);
    fprintf('TC RMSE=[%.1f %.1f %.1f] C | runtime=%.2f s\n', ...
        c.rmseTC(1),c.rmseTC(2),c.rmseTC(3),c.runtime);
end

%% Assemble summary table; retain raw profiles for independent inspection.
Ncol=zeros(nCases,1); output=zeros(nCases,1); t10=nan(nCases,1);
co2RMSE=zeros(nCases,1); dpRMSE=zeros(nCases,1);
dpEnd=zeros(nCases,1); TC2=zeros(nCases,1); TC3=zeros(nCases,1);
TC4=zeros(nCases,1); maxCO2=zeros(nCases,1); maxTotal=zeros(nCases,1);
wallEnd=zeros(nCases,1); tRuntime=zeros(nCases,1);
for j=1:nCases
    c=cases{j};
    Ncol(j)=c.N; output(j)=c.yOut(end); t10(j)=c.t10late_min;
    co2RMSE(j)=c.rmseCO2; dpRMSE(j)=c.rmseDP;
    dpEnd(j)=c.dP(end); TC2(j)=c.rmseTC(1);
    TC3(j)=c.rmseTC(2); TC4(j)=c.rmseTC(3);
    maxCO2(j)=max(abs(c.Rco2)); maxTotal(j)=max(abs(c.Rtotal));
    wallEnd(j)=mean(c.Tw(end,:))-273.15;
    tRuntime(j)=c.runtime;
end
summaryTable = table(Ncol,output,t10,co2RMSE,dpRMSE,dpEnd, ...
    TC2,TC3,TC4,wallEnd,maxCO2,maxTotal,tRuntime, ...
    'VariableNames',{'N','CO2out80_volpct','late_t10_min', ...
    'CO2_RMSE_20to75_volpct','dP_RMSE_30to75_Pa','dP80_Pa', ...
    'TC2_RMSE_C','TC3_RMSE_C','TC4_RMSE_C','mean_Twall80_C', ...
    'max_CO2_residual_mol','max_total_residual_mol','runtime_s'});

% Finest *tested* grid is a numerical reference, never an exact solution.
ref=cases{end};
rows=nCases-1;
Ncomp=zeros(rows,1); deltaFinal=zeros(rows,1); deltaT10=nan(rows,1);
curveCO2=zeros(rows,1); curveDP=zeros(rows,1); curveTC=zeros(rows,1);
curveTbed=zeros(rows,1);
for j=1:rows
    c=cases{j}; Ncomp(j)=c.N;
    deltaFinal(j)=abs(c.yOut(end)-ref.yOut(end));
    if isfinite(c.t10late_min) && isfinite(ref.t10late_min)
        deltaT10(j)=abs(c.t10late_min-ref.t10late_min);
    end
    curveCO2(j)=sqrt(mean((c.yOut-ref.yOut).^2));
    curveDP(j)=sqrt(mean((c.dP-ref.dP).^2));
    curveTC(j)=sqrt(mean((c.TwTC(:)-ref.TwTC(:)).^2));
    curveTbed(j)=sqrt(mean((c.meanT-ref.meanT).^2));
end
differenceTable=table(Ncomp,deltaFinal,deltaT10,curveCO2,curveDP, ...
    curveTC,curveTbed,'VariableNames',{'N','abs_CO2out80_gap_volpct', ...
    'abs_late_t10_gap_min','CO2_curve_RMSE_volpct', ...
    'dP_curve_RMSE_Pa','wall_TC_curve_RMSE_C','bed_T_curve_RMSE_K'});

fprintf('\nGRID SUMMARY: comparison to measured cycle 3 (NOT independent calibration)\n');
disp(summaryTable);
fprintf('\nDIFFERENCES AGAINST N=%d REFERENCE (NOT EXACT SOLUTION)\n',ref.N);
disp(differenceTable);
fprintf('Initial hot-bed CO2 peak is not a standard breakthrough crossing.\n');
fprintf('Late t10 uses the first UPWARD crossing after the model\n');
fprintf('has reached its minimum outlet CO2 after 20 minutes.\n');

%% Save machine-readable results and plots.
outDir=fullfile(folder,'results_integrated_convergence');
if ~exist(outDir,'dir'),mkdir(outDir);end
writetable(summaryTable,fullfile(outDir,'integrated_grid_summary.csv'));
writetable(differenceTable,fullfile(outDir,'integrated_grid_differences.csv'));
save(fullfile(outDir,'integrated_grid_profiles.mat'), ...
    'cases','summaryTable','differenceTable','Nlist','-v7');

% 1. CO2 all-cycle and late stage, with the measurement for reference.
colors=lines(nCases);
f=figure('Name','Integrated grid convergence: CO2','Color','w');
subplot(1,2,1);hold on;
plot(expData.time_min,expData.CO2_out_volpct,'Color',[.65 .65 .65], ...
    'DisplayName','Measured sensor');
for j=1:nCases
    plot(cases{j}.time_min,cases{j}.yOut,'LineWidth',1.5, ...
        'Color',colors(j,:),'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlim([0 80]);ylim([0 .35]); grid on;
xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
title('Entire cycle (initial sensor spike clipped)');legend('Location','best');
subplot(1,2,2);hold on;
plot(expData.time_min,expData.CO2_out_volpct,'Color',[.65 .65 .65], ...
    'DisplayName','Measured sensor');
for j=1:nCases
    plot(cases{j}.time_min,cases{j}.yOut,'LineWidth',1.5, ...
        'Color',colors(j,:),'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlim([30 80]);ylim([0 .18]);grid on;
xlabel('Adsorption time [min]');ylabel('Outlet CO2 [vol%]');
title('Late CO2 response / grid differences');legend('Location','best');
saveas(f,fullfile(outDir,'grid_CO2_comparison.png'));

% 2. Pressure drop and all three thermocouples.
f=figure('Name','Integrated grid convergence: pressure and temperature','Color','w');
subplot(2,2,1);hold on;
plot(expData.time_min,expData.bed_dP_Pa,'Color',[.65 .65 .65], ...
    'DisplayName','Measured dP');
for j=1:nCases
    plot(cases{j}.time_min,cases{j}.dP,'Color',colors(j,:), ...
        'LineWidth',1.4,'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlim([0 80]);xlabel('Time [min]');ylabel('Bed dP [Pa]');
title('Pressure drop');grid on;legend('Location','best');
for tc=1:3
    subplot(2,2,tc+1);hold on;
    measured=expData.(['TC' num2str(tc+1) '_C']);
    plot(expData.time_min,measured,'Color',[.65 .65 .65], ...
        'DisplayName','Measured wall TC');
    for j=1:nCases
        plot(cases{j}.time_min,cases{j}.TwTC(:,tc)-273.15, ...
            'Color',colors(j,:),'LineWidth',1.4, ...
            'DisplayName',sprintf('N=%d',Nlist(j)));
    end
    xlim([0 80]);xlabel('Time [min]');ylabel('Wall T [C]');
    title(sprintf('Thermocouple TC%d',tc+1));grid on;
    legend('Location','best');
end
saveas(f,fullfile(outDir,'grid_pressure_temperature.png'));

% 3. Mass conservation must remain acceptable as N increases.
f=figure('Name','Integrated grid convergence: conservation','Color','w');
subplot(2,1,1);hold on;
for j=1:nCases
    plot(cases{j}.time_min,cases{j}.Rco2,'Color',colors(j,:), ...
        'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlabel('Time [min]');ylabel('CO2 residual [mol]');
title('Gas + sorbent CO2 conservation');grid on;legend('Location','best');
subplot(2,1,2);hold on;
for j=1:nCases
    plot(cases{j}.time_min,cases{j}.Rtotal,'Color',colors(j,:), ...
        'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlabel('Time [min]');ylabel('Total residual [mol]');
title('Total molar conservation');grid on;legend('Location','best');
saveas(f,fullfile(outDir,'grid_mass_conservation.png'));

% 4. Direct grid-to-fine reference differences (same times).
f=figure('Name','Integrated grid convergence: numerical differences','Color','w');
subplot(2,2,1);hold on;
for j=1:rows
    plot(cases{j}.time_min,cases{j}.yOut-ref.yOut, ...
        'Color',colors(j,:),'LineWidth',1.5, ...
        'DisplayName',sprintf('N=%d minus %d',Nlist(j),ref.N));
end
xlabel('Time [min]');ylabel('CO2 difference [vol%]');grid on;
title('CO2 curve difference');legend('Location','best');
subplot(2,2,2);hold on;
for j=1:rows
    plot(cases{j}.time_min,cases{j}.dP-ref.dP, ...
        'Color',colors(j,:),'LineWidth',1.5, ...
        'DisplayName',sprintf('N=%d minus %d',Nlist(j),ref.N));
end
xlabel('Time [min]');ylabel('dP difference [Pa]');grid on;
title('Pressure curve difference');legend('Location','best');
subplot(2,2,3);hold on;
for j=1:rows
    err=max(abs(cases{j}.TwTC-ref.TwTC),[],2);
    plot(cases{j}.time_min,err,'Color',colors(j,:), ...
        'LineWidth',1.5,'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlabel('Time [min]');ylabel('Max |delta TC| [C]');grid on;
title('Largest wall-TC difference');legend('Location','best');
subplot(2,2,4);hold on;
for j=1:rows
    plot(cases{j}.time_min,cases{j}.meanT-ref.meanT, ...
        'Color',colors(j,:),'LineWidth',1.5, ...
        'DisplayName',sprintf('N=%d',Nlist(j)));
end
xlabel('Time [min]');ylabel('Mean T difference [K]');grid on;
title('Mean bed-temperature difference');legend('Location','best');
saveas(f,fullfile(outDir,'grid_direct_differences.png'));

fprintf('\nSaved summary, profiles and plots in:\n%s\n',outDir);
fprintf('Next: judge convergence from BOTH CO2 and thermal/pressure differences.\n');
fprintf('Do not interpret low conservation residuals as grid independence.\n');

report=struct('summary',summaryTable,'differences',differenceTable, ...
    'cases',{cases},'referenceN',ref.N,'output_folder',outDir);
end

function p = setup_integrated_parameters(N,data)
% Keep this in sync with run_steve_integrated_adsorption.m baseline.
p=steve_parameters();
p.N=N; p.dz=p.L/N; p.mCell=p.mSorbent/N; p.VgasCell=p.Vvoid/N;
p.kLDF=0.020;  % Trial kinetic coefficient; DO NOT retune across grids.
p.dParticle=1.184e-3; % Fitted EFFECTIVE hydraulic resistance.
p.Kvisc=150*(1-p.epsilon)^2/(p.epsilon^3*p.dParticle^2);
p.Kinert=1.75*(1-p.epsilon)/(p.epsilon^3*p.dParticle);
p.tempDependentViscosity=true;

win=data.time_min>=20 & data.time_min<=75;
p.Pout_ads=1000*median(data.Pout_abs_kPa(win),'omitnan');
p.yCO2=median(data.CO2_in_volpct(win),'omitnan')/100;
p.Qstd=median(data.flow_in_SLPM(win),'omitnan')*1e-3/60;
p.nDotIn=p.Pstd*p.Qstd/(p.R*p.Tstd);

% Thermal parameters -- unchanged from integrated adsorption driver.
p.t_wall=0.0012446;
p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920; p.Cp_g=1010.6;
p.k_eff=0.50; p.h_int=45; p.h_ext=0;
p.k_wall=16; p.rho_wall=7900; p.Cp_wall=500;
p.T_feed=294; p.T_backflow=294; p.T_ambient=294;
p.includeHeatOfAdsorption=false;
p.heatAdsorption_J_mol=36000;
p.Q_extern_bed=0;
p.zTC=[0.1651; 0.2540; 0.3429];
end

function x0 = setup_integrated_initial_state(p,data)
N=p.N;
z=((1:N)'-0.5)*p.dz;
TwallTC0=[data.TC2_C(1);data.TC3_C(1);data.TC4_C(1)]+273.15;
Tw0=interp1(p.zTC,TwallTC0,z,'linear','extrap');
T0=Tw0; % Provisional initial local thermal equilibrium.

% Reconstruct initial steady flow pressure using local Ergun resistance.
P0=zeros(N,1); P_right=p.Pout_ads;
for i=N:-1:1
    mu=steve_gas_viscosity(T0(i),p);
    a=p.Kvisc*mu/p.A; b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T0(i)*(a*p.nDotIn+b*p.nDotIn^2);
    P0(i)=sqrt(P_right^2+K*p.dz);
    P_right=sqrt(P0(i)^2+K*p.dz);
end
q0=0.03722*ones(N,1); % Trial loading after simplified desorption.
x0=[P0/p.Pscale;zeros(N,1);q0;T0;Tw0;0;0];
end

function c = summarize_integrated_case(t,x,p,data,runtime)
N=p.N;
z=((1:N)'-0.5)*p.dz;
P=x(:,1:N)*p.Pscale;
y=x(:,N+1:2*N); q=x(:,2*N+1:3*N);
T=x(:,3*N+1:4*N); Tw=x(:,4*N+1:5*N);
nt=numel(t);
yOut=zeros(nt,1); DP=zeros(nt,1); TwTC=zeros(nt,3);
for it=1:nt
    [~,d]=steve_integrated_adsorption_rhs(t(it),x(it,:)',p);
    if d.F(end)<=0
        error('Reversed outlet flow at %.1f min, N=%d.',t(it)/60,N);
    end
    yOut(it)=100*d.Fco2(end)/d.F(end);
    mu=steve_gas_viscosity(T(it,1),p);
    a=p.Kvisc*mu/p.A; b=p.Kinert*p.MWgas/p.A^2;
    K=p.R*T(it,1)*(a*p.nDotIn+b*p.nDotIn^2);
    Pin=sqrt(P(it,1)^2+K*p.dz);
    DP(it)=Pin-p.Pout_ads;
    TwTC(it,:)=interp1(z,Tw(it,:)',p.zTC,'linear','extrap')';
end

nGas=p.VgasCell*P./(p.R*T);
ntotal=sum(nGas,2)+p.mCell*sum(q,2);
nco2=sum(nGas.*y,2)+p.mCell*sum(q,2);
Rtotal=ntotal-ntotal(1)+x(:,5*N+2)-p.nDotIn*t;
Rco2=nco2-nco2(1)+x(:,5*N+1)-p.nDotIn*p.yCO2*t;

expT=data.time_min(:); modelT=t/60;
co2Pred=interp1(modelT,yOut,expT,'linear');
win=(expT>=20 & expT<=75) & isfinite(data.CO2_out_volpct);
rmseCO2=sqrt(mean((co2Pred(win)-data.CO2_out_volpct(win)).^2));

dpPred=interp1(modelT,DP,expT,'linear');
win=(expT>=30 & expT<=75) & isfinite(data.bed_dP_Pa);
rmseDP=sqrt(mean((dpPred(win)-data.bed_dP_Pa(win)).^2));

rmseTC=zeros(1,3);
for tc=1:3
    measured=data.(['TC' num2str(tc+1) '_C']);
    pred=interp1(modelT,TwTC(:,tc)-273.15,expT,'linear');
    win=(expT>=0 & expT<=80) & isfinite(measured);
    rmseTC(tc)=sqrt(mean((pred(win)-measured(win)).^2));
end

% A conventional first crossing would be invalid here: the hot bed
% causes an INITIAL elevated CO2 transient. Report only late upcrossing.
lateIndices=find(modelT>=20);
[~,relativeMin]=min(yOut(lateIndices));
idxMin=lateIndices(relativeMin);
yratio=yOut/(100*p.yCO2);
t10late=late_upward_crossing(modelT,yratio,idxMin,0.10);

c=struct('N',N,'time_s',t,'time_min',modelT, ...
    'z_m',z,'P',P,'y',y,'q',q,'T',T,'Tw',Tw, ...
    'meanT',mean(T,2),'TwTC',TwTC, ...
    'yOut',yOut,'dP',DP,'Rco2',Rco2,'Rtotal',Rtotal, ...
    'rmseCO2',rmseCO2,'rmseDP',rmseDP, ...
    'rmseTC',rmseTC,'t10late_min',t10late,'runtime',runtime);
end

function timeCross = late_upward_crossing(t,y,startIndex,threshold)
timeCross=NaN;
if startIndex>=numel(t), return; end
for i=startIndex+1:numel(t)
    if y(i-1)<threshold && y(i)>=threshold
        denom=y(i)-y(i-1);
        if denom~=0
            timeCross=t(i-1)+(threshold-y(i-1))*(t(i)-t(i-1))/denom;
        else
            timeCross=t(i);
        end
        return;
    end
end
end

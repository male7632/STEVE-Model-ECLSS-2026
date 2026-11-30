function report = validate_steve_full_cycle(sim, referenceCSV)
% VALIDATE_STEVE_FULL_CYCLE Compare a 160-min integrated STEVE run with
% adsorption cycle 3 and the immediately following desorption interval
% in 20220120.csv (provided as a compact, sampled reference CSV).
%
%   report = validate_steve_full_cycle(results);
%   report = validate_steve_full_cycle(); % loads results_full_cycle/*.mat
%   report = validate_steve_full_cycle(results, 'path/to/reference.csv');
%
% This script DOES validate predicted wall T against TC1 T2/T3/T4.
% It DOES NOT validate the vacuum pressure, exhaust composition, or heater
% power: the recorded downstream pressure/CO2 channels are not established
% to be vacuum-port measurements, and heater duty is not electrical power.
%
% The reference is 1-min time-centered medians (+/-15 s) from cycle 3.
% Phase start is the 3rd rising edge of raw 'Flow Off/On SP'.
% Both thermal state and reference mapping assume TC axial positions from
% the existing full-cycle model; verify physical TC positions in STEVE guide.

folder = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(sim)
    matFile = fullfile(folder,'results_full_cycle','integrated_full_cycle_results.mat');
    if ~isfile(matFile)
        error(['Full-cycle results not found at %s. First run ', ...
            'results = run_steve_integrated_full_cycle(160); ', ...
            'then validate_steve_full_cycle(results).'], matFile);
    end
    s = load(matFile,'results'); sim = s.results;
elseif ischar(sim) || isstring(sim)
    s = load(char(sim),'results'); sim = s.results;
end
if nargin < 2 || isempty(referenceCSV)
    referenceCSV = fullfile(folder,'STEVE_cycle3_full_reference_1min.csv');
end
if ~isfile(referenceCSV)
    error('Reference CSV not found: %s',referenceCSV);
end
ref = readtable(referenceCSV);
needed = {'time_min','TC2_C','TC3_C','TC4_C', ...
    'P_downstream_abs_kPa','CO2_downstream_volpct', ...
    'heater_duty_pct','vacuum_pump_command'};
for i=1:numel(needed)
    assert(ismember(needed{i},ref.Properties.VariableNames), ...
        'Missing reference column: %s',needed{i});
end
requiredResults = {'timeAds_s','timeDes_s','z_m','adsorption_states', ...
    'desorption_states','parameters','heating_W', ...
    'desorption_exhaust_mol_s','desorption_exhaust_CO2_volpct'};
for i=1:numel(requiredResults)
    assert(isfield(sim,requiredResults{i}), ...
        'Simulation results missing field: %s',requiredResults{i});
end

% Decode exactly the existing full-cycle solver's [P,y,q,T,Tw,meters]
% state ordering. Temperature states are kelvin.
z = sim.z_m(:); N = numel(z);
tA = sim.timeAds_s(:)/60;
tD = sim.parameters.tAds/60 + sim.timeDes_s(:)/60;
assert(numel(z)>=5 && all(diff(z)>0),'Bad axial coordinate vector');
assert(size(sim.adsorption_states,2)>=5*N && ...
       size(sim.desorption_states,2)>=5*N, 'State vector too short');
TwA = sim.adsorption_states(:,4*N+(1:N)) - 273.15;
TwD = sim.desorption_states(:,4*N+(1:N)) - 273.15;
TD  = sim.desorption_states(:,3*N+(1:N)) - 273.15;
PD  = sim.desorption_states(:,1:N) * sim.parameters.Pscale / 1000;

if isfield(sim.parameters,'zTC')
    zTC = sim.parameters.zTC(:);
else
    zTC = [0.1651;0.254;0.3429];
end
assert(numel(zTC)==3,'Expected TC2, TC3, TC4 position mapping');
% Columns = sensors, rows = time. MATLAB interp1 treats each time as
% a separate column when the spatial coordinate is the first dimension.
TaPred = interp1(z,TwA.',zTC,'linear','extrap').';
TdPred = interp1(z,TwD.',zTC,'linear','extrap').';
tAll = [tA(1:end-1);tD];
TpredAll = [TaPred(1:end-1,:);TdPred];
refTime = ref.time_min(:);
meas = [ref.TC2_C(:),ref.TC3_C(:),ref.TC4_C(:)];
TCnames = {'TC2';'TC3';'TC4'};

% Equal-weight time-domain metrics. The measured values are 1-min medians
% interpolated to the 30-second model output timestamps.
phaseNames = {'Adsorption','Desorption', ...
    'Desorption ramp (80-120)','Desorption hold (120-160)'};
phaseLimits = [0 80; 80 160; 80 120; 120 160];
rows = cell(numel(phaseNames)*3,9);row=0;
for ph=1:numel(phaseNames)
    use = tAll>=phaseLimits(ph,1) & tAll<=phaseLimits(ph,2);
    tt = tAll(use);
    for tc=1:3
        yref = interp1(refTime,meas(:,tc),tt,'linear',NaN);
        ymod = TpredAll(use,tc);
        good = isfinite(yref) & isfinite(ymod);
        assert(nnz(good)>10,'Too few valid temperature points');
        err = ymod(good)-yref(good);
        row=row+1;
        rows(row,:)={phaseNames{ph},TCnames{tc}, ...
            sqrt(mean(err.^2)),mean(abs(err)),mean(err), ...
            max(abs(err)),err(1),err(end),nnz(good)};
    end
end
metrics = cell2table(rows,'VariableNames', ...
    {'Phase','Thermocouple','RMSE_C','MAE_C','Bias_C', ...
     'MaxAbsError_C','StartError_C','EndError_C','NSamples'});

% Report heating-threshold times relative to the full 160-minute cycle.
% 200 C can remain NaN when a prescribed 200 C target is approached
% asymptotically without a true numerical crossing.
thresholds = [100,150,190,200];
tr = cell(numel(thresholds)*3,5);rr=0;
tRefD = refTime(refTime>=80 & refTime<=160);
for tc=1:3
    ym=interp1(refTime,meas(:,tc),tRefD,'linear',NaN);
    for k=1:numel(thresholds)
        threshold=thresholds(k);
        measuredTime = first_upward_crossing(tRefD,ym,threshold);
        predictedTime = first_upward_crossing(tD,TdPred(:,tc),threshold);
        rr=rr+1;
        tr(rr,:)={TCnames{tc},threshold,measuredTime,predictedTime, ...
                  predictedTime-measuredTime};
    end
end
timing=cell2table(tr,'VariableNames',{'Thermocouple', ...
    'Threshold_C','Measured_min','Modeled_min','ModelMinusMeasured_min'});

outDir=fullfile(folder,'results_full_cycle_validation');
if ~exist(outDir,'dir'),mkdir(outDir);end
writetable(metrics,fullfile(outDir,'thermal_RMSE_by_phase.csv'));
writetable(timing,fullfile(outDir,'desorption_temperature_threshold_times.csv'));

fprintf('\nSTEVE FULL-CYCLE EXPERIMENTAL VALIDATION (CYCLE 3)\n');
fprintf('-------------------------------------------------------\n');
fprintf('Simulation N = %d cells; data = 20220120.csv cycle 3\n',N);
fprintf('Measured thermal reference: one-minute medians, +/- 15 sec\n');
fprintf('Thermocouple axial coordinates: %.4f, %.4f, %.4f m\n',zTC);
fprintf('\nTEMPERATURE RMSE / bias (degrees C)\n');
for ph=1:4
    fprintf('%s\n',phaseNames{ph});
    for tc=1:3
        ix=(ph-1)*3+tc;
        fprintf('  %s: RMSE=%7.3f | bias=%+7.3f | end error=%+7.3f\n', ...
            TCnames{tc},metrics.RMSE_C(ix),metrics.Bias_C(ix), ...
            metrics.EndError_C(ix));
    end
end
fprintf('\nHEATING THRESHOLD CROSSINGS (full-cycle minute)\n');
for tc=1:3
    for k=1:numel(thresholds)
        ix=(tc-1)*numel(thresholds)+k;
        fprintf('  %s at %3d C: measured=%7.2f, model=%7.2f, difference=%+7.2f min\n', ...
            TCnames{tc},thresholds(k),timing.Measured_min(ix), ...
            timing.Modeled_min(ix),timing.ModelMinusMeasured_min(ix));
    end
end
stable=refTime>=90 & refTime<=150;
medDownP = median(ref.P_downstream_abs_kPa(stable),'omitnan');
medPump=median(ref.vacuum_pump_command(stable),'omitnan');
fprintf('\nEXPERIMENTAL INSTRUMENT CONTEXT\n');
fprintf('  Vacuum pump command median (90-150 min): %.2f\n',medPump);
fprintf('  Downstream ABS pressure median:          %.2f kPa\n',medDownP);
fprintf('  Model vacuum boundary:                    %.3f kPa\n', ...
    sim.parameters.Pdes/1000);
fprintf('  DO NOT use downstream ABS pressure as a measured 20 Torr bed pressure\n');
fprintf('  DO NOT interpret downstream CO2 sensor as measured vacuum exhaust purity\n');
fprintf('  DO NOT compare heater duty %% directly with prescribed heater watts\n');

% Figure 1: wall temperatures across both phases.
f1=figure('Color','w','Name','STEVE full cycle wall temperatures', ...
    'Position',[80 80 1100 850]);
for tc=1:3
    subplot(3,1,tc);hold on;
    plot(refTime,meas(:,tc),'-','Color',[0.48 0.48 0.48], ...
        'LineWidth',1.3,'DisplayName','Measured TC');
    plot(tAll,TpredAll(:,tc),'-','Color',[0.10 0.45 0.78], ...
        'LineWidth',1.7,'DisplayName','Model wall T');
    xline(80,'--k','Switch');
    xlabel('Full-cycle time [min]');ylabel('Temperature [C]');
    title(sprintf('%s: measured vs modeled wall temperature',TCnames{tc}));
    xlim([0 160]);ylim([0 240]);grid on;
    legend('Location','best');
end
saveas(f1,fullfile(outDir,'01_full_cycle_thermocouples.png'));

% Figure 2: desorption-focused wall temperatures and signed model errors.
f2=figure('Color','w','Name','STEVE desorption temperature comparison', ...
    'Position',[90 90 1200 760]);
for tc=1:3
    subplot(2,2,tc);hold on;
    mask=refTime>=80 & refTime<=160;
    plot(refTime(mask),meas(mask,tc),'-','Color',[0.48 0.48 0.48], ...
        'LineWidth',1.3,'DisplayName','Measured');
    plot(tD,TdPred(:,tc),'-','Color',[0.89 0.34 0.12], ...
        'LineWidth',1.8,'DisplayName','Model');
    yline(200,':','200 C');
    xlabel('Full-cycle time [min]');ylabel('Wall T [C]');
    title(sprintf('%s: desorption',TCnames{tc}));
    xlim([80 160]);ylim([0 240]);grid on;legend('Location','best');
end
subplot(2,2,4);hold on;
clrs=[0.20 0.49 0.76;0.90 0.40 0.13;0.45 0.60 0.26];
for tc=1:3
    mInterp=interp1(refTime,meas(:,tc),tD,'linear',NaN);
    plot(tD,TdPred(:,tc)-mInterp,'Color',clrs(tc,:), ...
        'LineWidth',1.5,'DisplayName',TCnames{tc});
end
yline(0,':k');xlim([80 160]);grid on;
xlabel('Full-cycle time [min]');ylabel('Model - measured [C]');
title('Desorption wall-temperature errors');legend('Location','best');
saveas(f2,fullfile(outDir,'02_desorption_temperature_validation.png'));

% Figure 3: heating prescription and available measured control commands.
f3=figure('Color','w','Name','STEVE heater command context', ...
    'Position',[100 100 1000 740]);
subplot(3,1,1);
plot(tD,sim.heating_W(:),'LineWidth',1.7);grid on;xlim([80 160]);
ylabel('Model heating [W]');title('Prescribed heating input: NOT measured heater power');
subplot(3,1,2);
plot(refTime,ref.heater_duty_pct,'Color',[0.80 0.32 0.14]);
grid on;xlim([80 160]);ylabel('Recorded duty [%]');
title('Experimental heater duty-cycle command: NOT power in watts');
subplot(3,1,3);
plot(refTime,ref.vacuum_pump_command,'LineWidth',1.4);hold on;
plot(refTime,ref.heater_command,'LineWidth',1.1);grid on;xlim([80 160]);
ylim([-0.2 1.2]);xlabel('Full-cycle time [min]');ylabel('Command [0/1]');
legend('Vacuum pump','Heater enable','Location','best');
saveas(f3,fullfile(outDir,'03_heating_control_diagnostics.png'));

% Figure 4: physically separate model vacuum-port and sensor channels.
f4=figure('Color','w','Name','STEVE desorption sensor applicability', ...
    'Position',[110 110 1180 760]);
subplot(2,2,1);
plot(tD,PD(:,1),'LineWidth',1.4);hold on;
plot(tD,PD(:,end),'LineWidth',1.4);
yline(sim.parameters.Pdes/1000,'--');grid on;xlim([80 160]);
ylabel('Model gas P [kPa]');title('Predicted bed pressure (vacuum boundary)');
legend('Vacuum end cell','Sealed end cell','Setpoint','Location','best');
subplot(2,2,2);
plot(refTime,ref.P_downstream_abs_kPa,'LineWidth',1.2);hold on;
plot(refTime,ref.P_upstream_abs_kPa,'LineWidth',1.1);
grid on;xlim([80 160]);ylabel('Sensor pressure [kPa]');
title('Recorded absolute pressures: port mapping unverified');
legend('Downstream ABS','Upstream ABS','Location','best');
subplot(2,2,3);
plot(tD,sim.desorption_exhaust_mol_s,'LineWidth',1.4);
grid on;xlim([80 160]);ylabel('Model exhaust [mol/s]');
xlabel('Full-cycle time [min]');title('Modeled vacuum exhaust flow');
subplot(2,2,4);
plot(refTime,ref.CO2_downstream_volpct,'LineWidth',1.2);
grid on;xlim([80 160]);ylabel('Sensor CO2 [vol%]');
xlabel('Full-cycle time [min]');
title('Downstream sensor: NOT verified as vacuum exhaust');
saveas(f4,fullfile(outDir,'04_desorption_sensor_diagnostics.png'));

report=struct('thermalMetrics',metrics,'heatingTiming',timing, ...
    'reference',ref,'reference_file',referenceCSV, ...
    'N',N,'validation_folders',outDir, ...
    'vacuum_pressure_validated',false, ...
    'vacuum_CO2_validated',false, ...
    'heater_power_validated',false);
save(fullfile(outDir,'full_cycle_validation_report.mat'),'report');
fprintf('\nSaved four plots, two metric CSVs and MAT report in:\n%s\n',outDir);
fprintf('NOTE: thermocouple fit uses assumed axial sensor mapping and trial wall properties.\n');
end

function tCross = first_upward_crossing(t,y,threshold)
t=t(:);y=y(:);finite=isfinite(t)&isfinite(y);
t=t(finite);y=y(finite); tCross=NaN;
if numel(t)<2,return;end
if y(1)>=threshold,tCross=t(1);return;end
j=find(y(1:end-1)<threshold & y(2:end)>=threshold,1,'first');
if ~isempty(j)
    dy=y(j+1)-y(j);
    if dy==0,tCross=t(j+1);else
        tCross=t(j)+(t(j+1)-t(j))*(threshold-y(j))/dy;
    end
end
end

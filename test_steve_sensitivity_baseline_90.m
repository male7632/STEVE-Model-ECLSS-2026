function test_steve_sensitivity_baseline_90
% Optional but strongly recommended: prove this non-destructive worker
% reproduces the previously validated 90-cell baseline, then proceed.
root=fileparts(mfilename('fullpath'));
pth=fullfile(root,['results_full_cycle_23p000W_N90_' ...
    'qMax5p95200_k0p02000_flow8p000SLPM'],...
    'integrated_full_cycle_results.mat');
assert(exist(pth,'file')==2,...
    'Saved 90-cell reference unavailable. Put add-on next to results folders.');
saved=load(pth,'results');r0=saved.results;
assert(r0.parameters.N==90 && abs(r0.parameters.Qstd*60000-8)<1e-10);
chem=struct('qMax',5.952,'kLDF',.020);
r=steve_sensitivity_full_cycle(90,23,chem,8,1.184e-3,...
    'baseline_equivalence_test');
N=90;
yDelta=abs(r.adsorption_yout_volpct(end)-r0.adsorption_yout_volpct(end));
qDelta=abs(mean(r.adsorption_states(end,2*N+1:3*N))-...
    mean(r0.adsorption_states(end,2*N+1:3*N)));
heatDelta=abs(r.desorption_states(end,5*N+6)-...
    r0.desorption_states(end,5*N+6));
co2=max(abs([r.CO2_residual_ads_mol(:);r.CO2_residual_des_mol(:)]));
cp=max(abs([r.Cp_energy_residual_ads_J(:);r.Cp_energy_residual_des_J(:)]));
fprintf('Worker vs saved baseline Y80 difference: %.5g vol%%\n',yDelta);
fprintf('Worker vs saved baseline final ads q difference: %.5g mol/kg\n',qDelta);
fprintf('Worker vs saved baseline heater energy difference: %.5g J\n',heatDelta);
fprintf('Worker maximum residuals: CO2 %.5g mol, Cp energy %.5g J\n',co2,cp);
% Tight enough to detect an accidentally changed model equation while
% allowing small ODE output differences from the partitioned solver.
assert(yDelta<1e-4 && qDelta<1e-4 && heatDelta<0.1 && ...
    co2<1e-7 && cp<1e-3,...
    'Baseline equivalence FAILED; do not start parameter sweep.');
fprintf('STEVE SENSITIVITY WORKER BASELINE EQUIVALENCE PASSED.\n');
end

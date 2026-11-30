function full = confirm_steve_selected_full_cycle(study)
% CONFIRM_STEVE_SELECTED_FULL_CYCLE  Reintegrate adsorption AND desorption.
%
%   full = confirm_steve_selected_full_cycle(study);
%
% This is intentionally separate from the quick adsorption-only sweep.
% It reruns the complete full-cycle solver using the Jan 20-selected qMax,
% kLDF and fixed 23 W regeneration heat. Thus CO2, molar, Cp-energy
% conservation is checked across the vacuum switch and desorption too.

assert(isstruct(study) && isfield(study,'selected'),...
    'Pass the structure from run_steve_adsorption_sensitivity.');
p=study.selected.parameters;
assert(abs(p.Qregen_total_W-23)<1e-12 && ...
    abs(p.dParticle-1.184e-3)<1e-12,...
    'Thermal power or hydraulic resistance changed unexpectedly.');

% Requires the updated THREE-argument run_steve_integrated_full_cycle.m.
full=run_steve_integrated_full_cycle(study.N,23,...
    struct('qMax',p.qMax,'kLDF',p.kLDF));
assert(abs(full.parameters.qMax-p.qMax)<1e-12);
assert(abs(full.parameters.kLDF-p.kLDF)<1e-12);
assert(abs(full.parameters.Qregen_total_W-23)<1e-12);
assert(abs(full.parameters.dParticle-1.184e-3)<1e-12);

% Both use identical adsorption setup and ODE tolerances. Differences
% beyond this threshold would indicate an implementation mismatch.
t0=study.selected.time_s(:);
assert(isequal(t0,full.timeAds_s(:)));
err=max(abs(study.selected.adsorption_yout_volpct(:)-...
    full.adsorption_yout_volpct(:)));
assert(err<1e-5,...
    'Selected adsorption-only solver differs from full-cycle by %g vol%%.',err);
maxCO2=max(abs([full.CO2_residual_ads_mol(:);full.CO2_residual_des_mol(:)]));
maxTot=max(abs([full.total_residual_ads_mol(:);full.total_residual_des_mol(:)]));
maxE=max(abs([full.Cp_energy_residual_ads_J(:);...
              full.Cp_energy_residual_des_J(:)]));
assert(maxCO2<1e-7 && maxTot<1e-7 && maxE<1e-3,...
    'Full-cycle selected candidate failed conservation limits.');
fprintf('\nSELECTED-CASE FULL-CYCLE CHECK PASSED\n');
fprintf('qMax=%.5g mol/kg, kLDF=%.5g 1/s; heat 23 W, hydraulic d 1.184 mm\n',...
    p.qMax,p.kLDF);
fprintf('Adsorption outlet numerical agreement: %.3g vol%%\n',err);
fprintf('Max CO2/total/Cp residuals: %.3e mol / %.3e mol / %.3e J\n',...
    maxCO2,maxTot,maxE);
fprintf('Full-cycle results saved at: %s\n',full.output_folder);
fprintf('These checks validate numerical consistency, not experimental regeneration.\n');
end

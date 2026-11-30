function test_steve_adsorption_sensitivity()
% Quick smoke test: physics knobs, ADSORPTION-only solver and conservation.
p=steve_parameters();
P=101325; y=0.003; T=294; q=0.04;
baseEq=steve_equilibrium(P,y,T,p);
assert(baseEq>0 && baseEq<p.qMax);
p2=p; p2.qMax=1.25*p.qMax;
assert(steve_equilibrium(P,y,T,p2)>baseEq,...
    'Increasing qMax must increase predicted equilibrium loading.');
rate=steve_adsorption_rate(q,y,P,T,p);
p2=p;p2.kLDF=2*p.kLDF;
rate2=steve_adsorption_rate(q,y,P,T,p2);
assert(abs(rate2-2*rate)<1e-10,...
    'LDF rate must scale with kLDF at a fixed model state.');

r=steve_adsorption_trial(10);
assert(r.N==10 && abs(r.parameters.Qregen_total_W-23)<1e-12);
assert(abs(r.parameters.dParticle-1.184e-3)<1e-12);
assert(abs(r.parameters.qMax-p.qMax)<1e-12);
assert(abs(r.parameters.kLDF-0.020)<1e-12);
assert(abs(r.fixed_initial_loading_mol_kg-0.03722)<1e-12);
assert(numel(r.time_min)==161 && abs(r.time_min(end)-80)<1e-12);
assert(r.max_CO2_residual_mol<1e-7);
assert(r.max_total_residual_mol<1e-7);
assert(r.max_Cp_energy_residual_J<1e-3);
assert(isfinite(r.adsorption_yout_volpct(end)));
fprintf('STEVE adsorption parameter sensitivity smoke tests PASSED.\n');
fprintf('N=10 y80=%.5f vol%%, max CO2 residual=%.3e mol, Cp residual=%.3e J\n',...
    r.adsorption_yout_volpct(end),r.max_CO2_residual_mol,...
    r.max_Cp_energy_residual_J);
end

function test_steve_energy_budget_identity()
% Analytical identity unit test for the energy budget bookkeeping.
% Uses arbitrary nonuniform temperatures, flows, adsorption rates.
p=steve_parameters();
p.N=4; p.dz=p.L/p.N; p.mCell=p.mSorbent/p.N;
p.VgasCell=p.Vvoid/p.N;
p.kLDF=0.02;
p.t_wall=0.0012446;p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920;p.Cp_g=1010.6;p.k_eff=0.50;
p.h_int=45;p.h_ext=0;p.k_wall=16;
p.rho_wall=7900;p.Cp_wall=500;
p.T_feed=294;p.T_backflow=294;p.T_ambient=294;
p.includeHeatOfAdsorption=false;p.heatAdsorption_J_mol=36000;
p.Q_extern_bed=0;
p.tempDependentViscosity=true;
P=101325+[350;250;170;100];
y=[.0012;.0010;.0005;.0003]; q=[.02;.04;.06;.07];
T=[450;405;365;310];Tw=[460;413;353;315];
x=[P/p.Pscale;y;q;T;Tw;0;0];
b=steve_energy_budget_terms(x,p);
assert(abs(b.ledger_identity_W)<1e-9,...
    'Boundary enthalpy and internal mixing inventory ledger disagree.');
assert(abs(b.local_eq_identity_W)<1e-9,...
    'The local thermal equations are not energy-consistent.');
fprintf('STEVE energy budget identities PASSED.\n');
fprintf('Boundary/mixing discrepancy: %.3e W\n',b.ledger_identity_W);
fprintf('Local equation discrepancy:   %.3e W\n',b.local_eq_identity_W);
end

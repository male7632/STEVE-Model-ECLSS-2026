function test_steve_full_cycle_switch()
% Verify exact mass + Cp-sensible gas-energy balance of the idealized vent.
p=steve_parameters(); p.N=8;
p.dz=p.L/p.N;p.mCell=p.mSorbent/p.N;p.VgasCell=p.Vvoid/p.N;
p.T_ambient=294;
P=101000+1500*linspace(1,0,p.N)';
y=linspace(0.01,0.15,p.N)';
q=0.2*ones(p.N,1);
T=linspace(350,390,p.N)'; Tw=T+3;
xA=[P/p.Pscale;y;q;T;Tw;0;0];
[xD,vent]=steve_full_cycle_switch(xA,p);
nA=p.VgasCell*P./(p.R*T);
nD=p.VgasCell*p.Pdes./(p.R*T);
assert(abs(sum(nA)-sum(nD)-vent.total_mol)<1e-14);
assert(abs(sum(nA.*y)-sum(nD.*y)-vent.CO2_mol)<1e-14);
assert(abs(p.MWgas*p.Cp_g*sum((nA-nD).*(T-p.T_ambient))-...
    vent.gas_sensible_J)<1e-11);
assert(norm(xD(2*p.N+1:5*p.N)-xA(2*p.N+1:5*p.N),inf)==0);
assert(numel(xD)==5*p.N+7);
fprintf('STEVE instant-vacuum switch checks PASSED.\n');
end

function test_steve_energy_rhs()
% Unit and dimension smoke test; not experimental thermal validation.
p=steve_parameters();
p.N=5;p.dz=p.L/p.N;p.mCell=p.mSorbent/p.N;
p.VgasCell=p.Vvoid/p.N;
p.t_wall=0.0012446;p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920;p.Cp_g=1010.6;p.k_eff=.50;
p.h_int=45;p.h_ext=0;p.k_wall=16;
p.rho_wall=7900;p.Cp_wall=500;
p.T_feed=294;p.T_backflow=294;p.T_ambient=294;
p.includeHeatOfAdsorption=false;p.heatAdsorption_J_mol=36000;
p.Q_extern_bed=0;
T=294*ones(p.N,1);Tw=T;P=101325*ones(p.N,1);
F=p.nDotIn*ones(p.N+1,1);
qdot=zeros(p.N,1);
[dT,dTw,h]=steve_energy_rhs(T,Tw,P,F,qdot,p);
assert(max(abs(dT))<1e-12 && max(abs(dTw))<1e-12, ...
       'Uniform-temperature fixed-flow equilibrium should be stationary.');
assert(all(h.C_bed_J_K>0) && all(h.C_wall_J_K>0), ...
       'Effective heat capacity must be positive.');
% Now test cold incoming air into a hot bed: first cell should cool.
T=350*ones(p.N,1);Tw=T;
[dT,~,~]=steve_energy_rhs(T,Tw,P,F,qdot,p);
assert(dT(1)<0, 'First cell must cool with cold inflow.');
assert(max(abs(dT(2:end)))<1e-12, ...
       'Uniform internal temperature should have no incoming gradient.');
fprintf('STEVE thermal RHS smoke tests PASSED.\n');
fprintf('Nominal wall heat capacity per cell: %.4g J/K.\n',h.C_wall_J_K);
end

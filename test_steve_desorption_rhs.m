function test_steve_desorption_rhs()
% Unit-level checks, not an experimental validation.
p=steve_parameters();N=8;
p.N=N;p.dz=p.L/N;p.mCell=p.mSorbent/N;p.VgasCell=p.Vvoid/N;
p.t_wall=0.0012446;p.D_total=p.D+2*p.t_wall;
p.A_wall=pi*(p.D_total^2-p.D^2)/4;
p.Cp_z=920;p.Cp_g=1010.6;p.k_eff=.50;
p.h_int=45;p.h_ext=0;p.k_wall=16;p.rho_wall=7900;p.Cp_wall=500;
p.T_feed=294;p.T_backflow=294;p.T_ambient=294;
p.includeHeatOfAdsorption=false;p.heatAdsorption_J_mol=36000;
p.Q_extern_bed=0;p.Qregen_total_W=30;p.heaterTaper_K=8;
p.kLDF=.02;p.tempDependentViscosity=true;
T=330*ones(N,1);Tw=T;
x=[(p.Pdes+30)*ones(N,1)/p.Pscale;0.1*ones(N,1);...
   .4*ones(N,1);T;Tw;zeros(7,1)];
[dx,d]=steve_integrated_desorption_rhs(0,x,p);
assert(numel(dx)==numel(x)&&all(isfinite(dx)));
assert(d.F(1)<0&&d.F(end)==0,'Wrong vacuum-flow direction.');
assert(all(d.qdot<0),'Desorption must reduce sorbent loading.');
assert(all(d.Qheater_W>0),'Expected positive regeneration power.');
assert(dx(5*N+1)>0 && dx(5*N+2)>0,'Vacuum exhaust must be positive.');
% Verify instantaneous total mole balance of the continuous ODE.
nGas=p.VgasCell*(x(1:N)*p.Pscale)./(p.R*T);
dnGas=(p.VgasCell./(p.R.*T)).*p.Pscale.*dx(1:N)-...
       (nGas./T).*dx(3*N+1:4*N);
rTot=sum(dnGas)+p.mCell*sum(d.qdot)+dx(5*N+2);
rCO2=sum(y_dot_local(x,dx,nGas,p))+p.mCell*sum(d.qdot)+dx(5*N+1);
assert(abs(rTot)<1e-11,'Total inventory derivative does not conserve moles.');
assert(abs(rCO2)<1e-11,'CO2 inventory derivative does not conserve moles.');
% Cp-based energy identity: independent storage derivative vs ledger.
Cwall=p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
cpMol=p.MWgas*p.Cp_g;
dEdt=sum(cpMol.*(nGas.*dx(3*N+1:4*N)+(T-p.T_ambient).*dnGas))+...
     p.mCell*p.Cp_z*sum(dx(3*N+1:4*N))+...
     Cwall*sum(dx(4*N+1:5*N));
ledger_W=dx(5*N+3)-dx(5*N+4)+dx(5*N+5)+...
         dx(5*N+6)-dx(5*N+7);
assert(abs(dEdt-ledger_W)<1e-10,...
    'Desorption Cp-energy derivative/ledger identity failed.');
fprintf('STEVE integrated desorption RHS smoke tests PASSED.\n');
end
function v=y_dot_local(x,dx,nGas,p)
N=p.N;
y=x(N+1:2*N);
T=x(3*N+1:4*N);
dnGas=(p.VgasCell./(p.R.*T)).*p.Pscale.*dx(1:N)-...
       nGas./T.*dx(3*N+1:4*N);
v=nGas.*dx(N+1:2*N)+y.*dnGas;
end

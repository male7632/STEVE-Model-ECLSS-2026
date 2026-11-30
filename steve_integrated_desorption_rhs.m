function [dxdt,d] = steve_integrated_desorption_rhs(~,x,p)
% STEVE_INTEGRATED_DESORPTION_RHS
% Full 1D bed-only, reverse-flow, vacuum desorption with bed + wall energy.
%
% Original z=0 inlet is a fixed 20-Torr VACUUM EXHAUST. z=L is sealed.
% F is signed positive along +z; during desorption F(1)<0 generally.
% No pump capacity/transient, no helium purge, no heater hardware model.
%
% State = [P/Pscale(N); yCO2(N); q(N); T(N); Tw(N);
%          CO2_exhaust(mol); total_exhaust(mol);
%          boundary_sensible(J); gas_to_sorbent(J); sorption_heat(J);
%          prescribed_wall_heating(J); wall_losses(J)].
N=p.N;
assert(numel(x)==5*N+7,'Wrong desorption state length.');
P=x(1:N)*p.Pscale;
y=x(N+1:2*N);
q=x(2*N+1:3*N);
T=x(3*N+1:4*N);
Tw=x(4*N+1:5*N);
if any(P<=0) || any(T<=0) || any(Tw<=0)
    error('Nonphysical pressure/temperature during desorption.');
end

% LDF kinetics is SIGNED: negative rate releases CO2 from zeolite.
[qdot,qEq] = steve_adsorption_rate(q,min(max(y,0),1),P,T,p);

% Quasi-steady signed Ergun flows: vacuum at z=0, sealed z=L.
F=zeros(N+1,1);
F(1)=steve_ergun_flux(p.Pdes,P(1),p.dz/2,p,T(1));
for j=2:N
    F(j)=steve_ergun_flux(P(j-1),P(j),p.dz,p,...
        0.5*(T(j-1)+T(j)));
end
F(N+1)=0;

% Conservative first-order upwind CO2 flux, including reverse flow.
Fco2=zeros(N+1,1);
if F(1)<=0
    Fco2(1)=F(1)*y(1);
else
    % Vacuum-boundary backflow is not expected; flag downstream.
    Fco2(1)=F(1)*p.yCO2_backflow;
end
for j=2:N
    if F(j)>=0
        Fco2(j)=F(j)*y(j-1);
    else
        Fco2(j)=F(j)*y(j);
    end
end
% At z=L the boundary is sealed: Fco2(N+1)=0.

nGas=p.VgasCell.*P./(p.R.*T);
dnGas=F(1:N)-F(2:N+1)-p.mCell*qdot;
dnCO2=Fco2(1:N)-Fco2(2:N+1)-p.mCell*qdot;
dydt=(dnCO2-y.*dnGas)./nGas;

% Existing thermal model; add externally prescribed energy to the WALL.
[dTdt,dTwdt,heat]=steve_energy_rhs(T,Tw,P,F,qdot,p);
Qheater=steve_desorption_heating(Tw,p);
dTwdt=dTwdt+Qheater./heat.C_wall_J_K;

% Compressibility includes heating/cooling of the gas+sorbent temperature.
dPdt=(p.R.*T./p.VgasCell).*dnGas+(P./T).*dTdt;

% Five independent cumulative energy meters for the Cp-based model.
% Signed interface flux F(1) is NEGATIVE when gas exits at z=0.
CpMol=p.MWgas*p.Cp_g;
Tref=p.T_ambient;
if F(1)<=0
    Tleft=T(1);
else
    Tleft=p.T_backflow;
end
boundaryPower=CpMol*F(1)*(Tleft-Tref);
transferPower=CpMol*p.mCell*sum(qdot.*(T-Tref));
sorptionPower=sum(heat.Q_sorption);
heaterPower=sum(Qheater);
lossPower=sum(heat.Q_wall_loss);

% Vacuum exhaust is positive when molar gas escapes at z=0.
dxdt=[dPdt/p.Pscale;dydt;qdot;dTdt;dTwdt;
      -Fco2(1);-F(1);
      boundaryPower;transferPower;sorptionPower;heaterPower;lossPower];

if nargout>1
    d=struct('F',F,'Fco2',Fco2,'qdot',qdot,'qEq',qEq,...
        'P',P,'y',y,'q',q,'T',T,'Tw',Tw,'nGas',nGas,...
        'Qheater_W',Qheater,'sorption_W',sorptionPower,...
        'boundary_W',boundaryPower,'adsTransfer_W',transferPower,...
        'loss_W',lossPower,'vacuum_exhaust_mol_s',-F(1),...
        'vacuum_CO2_mol_s',-Fco2(1));
end
end

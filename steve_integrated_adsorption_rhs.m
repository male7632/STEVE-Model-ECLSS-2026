function [dxdt, diagnostics] = steve_integrated_adsorption_rhs(~, x, p)
% STEVE_INTEGRATED_ADSORPTION_RHS
% One *fully coupled* 1D adsorption RHS: mass + momentum + energy.
% State = [P/Pscale (N); yCO2 (N); q (N); T (N); Tw (N);
%          integrated_CO2_out; integrated_total_out].
% Uses original steve_adsorption_rate(), steve_ergun_flux(),
% and improved steve_energy_rhs(). Adsorption only.

N=p.N;
P  = x(1:N)*p.Pscale;
y  = x(N+1:2*N);
q  = x(2*N+1:3*N);
T  = x(3*N+1:4*N);
Tw = x(4*N+1:5*N);
if any(P<=0) || any(T<=0) || any(Tw<=0)
    error('Nonphysical integrated bed state.');
end

[qdot, qeq] = steve_adsorption_rate(q,min(max(y,0),1),P,T,p);

% Momentum at all faces. Fixed inlet MOLAR flow and outlet pressure.
F = zeros(N+1,1);
F(1)=p.nDotIn;
for j=2:N
    F(j)=steve_ergun_flux(P(j-1),P(j),p.dz,p,0.5*(T(j-1)+T(j)));
end
F(N+1)=steve_ergun_flux(P(N),p.Pout_ads,p.dz/2,p,T(N));

% Species flux; upstream boundary is fixed at the measured inlet yCO2.
Fco2=zeros(N+1,1);
Fco2(1)=F(1)*p.yCO2;
for j=2:N
    if F(j)>=0
        yFace=y(j-1);
    else
        yFace=y(j);
    end
    Fco2(j)=F(j)*yFace;
end
if F(N+1)>=0
    yFace=y(N);
else
    yFace=p.yCO2_backflow;
end
Fco2(N+1)=F(N+1)*yFace;

% Matter balance in gas cells, including CO2 exchange with the sorbent.
nGas = p.VgasCell.*P./(p.R.*T);
dnGas = F(1:N)-F(2:N+1)-p.mCell*qdot;
dnCO2 = Fco2(1:N)-Fco2(2:N+1)-p.mCell*qdot;
dydt = (dnCO2-y.*dnGas)./nGas;

% Thermal derivatives calculated using ACTUAL flow and adsorption rate.
[dTdt,dTwdt] = steve_energy_rhs(T,Tw,P,F,qdot,p);

% Gas compressibility equation MUST include dT/dt term.
dPdt = (p.R.*T./p.VgasCell).*dnGas + (P./T).*dTdt;

dxdt=[dPdt/p.Pscale; dydt; qdot; dTdt; dTwdt; ...
      Fco2(end); F(end)];

if nargout>1
    diagnostics.P=P;
    diagnostics.yCO2=y;
    diagnostics.q=q;
    diagnostics.T=T;
    diagnostics.Tw=Tw;
    diagnostics.qdot=qdot;
    diagnostics.qeq=qeq;
    diagnostics.F=F;
    diagnostics.Fco2=Fco2;
end
end

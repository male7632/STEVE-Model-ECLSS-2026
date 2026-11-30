function [xD0,vent] = steve_full_cycle_switch(xAdsEnd,p)
% STEVE_FULL_CYCLE_SWITCH  Instantaneous depressurization at t=80 min.
% No dynamic blowdown is resolved. Assumes vented gas at the existing local
% gas/sorbent temperature without cooling the solids, and no redistribution
% of gas composition during the idealized instant.
N=p.N;
assert(numel(xAdsEnd)>=5*N+2,'Unexpected adsorption state length.');
Pbefore=xAdsEnd(1:N)*p.Pscale;
y=xAdsEnd(N+1:2*N);
T=xAdsEnd(3*N+1:4*N);
Pafter=p.Pdes*ones(N,1);
assert(all(Pbefore>Pafter),'Cannot depressurize: bed below vacuum boundary.');

nBefore=p.VgasCell.*Pbefore./(p.R.*T);
nAfter=p.VgasCell.*Pafter./(p.R.*T);
nVented=nBefore-nAfter;
vent.total_mol=sum(nVented);
vent.CO2_mol=sum(nVented.*y);
vent.gas_sensible_J=p.MWgas*p.Cp_g*sum(nVented.*(T-p.T_ambient));
vent.gas_moles_before=sum(nBefore);
vent.gas_moles_after=sum(nAfter);
vent.P_before_Pa=Pbefore;
vent.P_after_Pa=Pafter;
vent.assumption=['Instantaneous pressure reset; composition, sorbent loading, ',...
 'sorbent and wall temperatures unchanged; no blowdown dynamics.'];

% Desorption counters, energy integrals zeroed at switch.
xD0=[Pafter/p.Pscale; xAdsEnd(N+1:5*N);zeros(7,1)];
end

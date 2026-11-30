function [dTdt, dTwdt, heat] = steve_energy_rhs(T, Tw, P, F, qdot, p)
% STEVE_ENERGY_RHS  Local-thermal-equilibrium sensible-energy approximation.
%   T:     N x 1 gas + zeolite temperature [K] (ONE shared temperature)
%   Tw:    N x 1 steel wall temperature [K]
%   P:     N x 1 absolute gas pressure [Pa]
%   F:     (N+1) x 1 SIGNED molar interface flows [mol/s]
%   qdot:  N x 1 CO2 loading rate [mol/(kg zeolite*s)]
%   p:     shared STEVE parameters + thermal fields added by driver.
%
% No heaters or pump dynamics are modeled. This is an approximate sensible
% thermal balance, not a complete compressible thermodynamics formulation.
% For ADSORPTION the optional heat of adsorption is OFF by default.

N = p.N;
T = T(:); Tw = Tw(:); P = P(:); qdot = qdot(:); F = F(:);
assert(numel(T)==N && numel(Tw)==N && numel(P)==N && ...
       numel(F)==N+1 && numel(qdot)==N, ...
       'Energy input dimensions do not match the spatial grid.');
assert(all(T>0) && all(P>0), 'Nonphysical thermal state.');

% Correct SI heat capacities per FINITE VOLUME [J/K].
% Cp_g is on a mass basis [J/kg/K]. Gas mass = n_g*MW_gas.
nGas = p.VgasCell .* P ./ (p.R.*T);
Cbed = p.mCell*p.Cp_z + nGas.*p.MWgas*p.Cp_g;
Cwall = p.rho_wall*p.Cp_wall*p.A_wall*p.dz;

% Signed upwind inflow-only enthalpy mixing (outgoing fluid is at local T).
% Captures reverse flow without presuming any velocity sign.
CpGasMolar = p.MWgas*p.Cp_g;   % [J/(mol*K)]
Qadv = zeros(N,1);
for i=1:N
    if i==1
        Tleft = p.T_feed;
    else
        Tleft = T(i-1);
    end
    if i==N
        Tright = p.T_backflow;
    else
        Tright = T(i+1);
    end
    if F(i)>0
        Qadv(i) = Qadv(i)+F(i)*CpGasMolar*(Tleft-T(i));
    end
    if F(i+1)<0
        Qadv(i) = Qadv(i)-F(i+1)*CpGasMolar*(Tright-T(i));
    end
end

% Conduction in gas + packed zeolite, zero axial-gradient at bed ends.
Tbefore = [T(1); T(1:end-1)];
Tafter  = [T(2:end); T(end)];
Qcond = (p.k_eff*p.A/p.dz).*(Tafter-2*T+Tbefore); % [W/cell]

% Sorbent-gas to wall interface [W/cell].  No separate solid-gas h term:
% T represents a local gas/sorbent equilibrium temperature.
Qwall_to_bed = p.h_int*pi*p.D*p.dz.*(Tw-T);

% Desorption is endothermic for positive heat of adsorption magnitude.
% This term is optional so the professor's simplification is retained.
if p.includeHeatOfAdsorption
    Qsorption = p.heatAdsorption_J_mol*p.mCell.*qdot;
else
    Qsorption = zeros(N,1);
end

% No explicit heater model. Allows *prescribed* external energy [W/cell]
% later; by default zero. NEVER claim the model heats itself to 200 C.
if isfield(p,'Q_extern_bed')
    Qexternal = p.Q_extern_bed(:);
    if isscalar(Qexternal), Qexternal=Qexternal*ones(N,1); end
else
    Qexternal = zeros(N,1);
end

% Steel wall axial conduction and environmental heat loss, both [W/cell].
Twbefore = [Tw(1); Tw(1:end-1)];
Twafter  = [Tw(2:end); Tw(end)];
Qwall_cond = (p.k_wall*p.A_wall/p.dz).*(Twafter-2*Tw+Twbefore);
Qwall_loss = p.h_ext*pi*p.D_total*p.dz.*(Tw-p.T_ambient);

dTdt  = (Qadv+Qcond+Qwall_to_bed+Qsorption+Qexternal)./Cbed;
dTwdt = (Qwall_cond-Qwall_to_bed-Qwall_loss)./Cwall;

if nargout>2
    heat.Q_adv = Qadv;
    heat.Q_conduction = Qcond;
    heat.Q_wall_to_bed = Qwall_to_bed;
    heat.Q_sorption = Qsorption;
    heat.Q_wall_loss = Qwall_loss;
    heat.C_bed_J_K = Cbed;
    heat.C_wall_J_K = Cwall;
end
end

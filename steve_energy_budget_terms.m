function b = steve_energy_budget_terms(x, p)
% STEVE_ENERGY_BUDGET_TERMS  Independent energy-ledger terms for adsorption.
% Returns powers [W]. See README for interpretation of the Cp-based budget.
% x has the original 5*N+2 integrated state layout. Works for either
% baseline solver state or state augmented with energy accumulators.
N = p.N;
P  = x(1:N)*p.Pscale;
y  = x(N+1:2*N);
q  = x(2*N+1:3*N);
T  = x(3*N+1:4*N);
Tw = x(4*N+1:5*N);

[~,d] = steve_integrated_adsorption_rhs(0,x(1:5*N+2),p);
[~,~,heat] = steve_energy_rhs(T,Tw,P,d.F,d.qdot,p);

cpMolar = p.MWgas*p.Cp_g; % J/(mol*K), approximate dry-air Cp
Tref = p.T_ambient;

% Adsorption calculation uses positive inlet/outlet molar flows.
assert(d.F(1)>0 && d.F(end)>0, ...
    'Audit assumes positive adsorption inlet and outlet flows.');

% Measured thermal storage ABOVE a fixed reference temperature.
nGas = p.VgasCell.*P./(p.R.*T);
Cwall = p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
b.gas_J = sum(nGas.*cpMolar.*(T-Tref));
b.zeolite_J = sum(p.mCell*p.Cp_z.*(T-Tref));
b.wall_J = sum(Cwall.*(Tw-Tref));
b.Estore_J = b.gas_J+b.zeolite_J+b.wall_J;

% Boundary flow of sensible enthalpy into control volume [W].
b.boundary_W = cpMolar*(d.F(1)*(p.T_feed-Tref) - ...
                        d.F(end)*(T(end)-Tref));

% Within current approximate energy equations, CO2 removed from the gas
% carries the gas-phase sensible enthalpy defined at local temperature.
% This is a phase-transfer bookkeeping correction, NOT a heating term.
b.adsTransfer_W = cpMolar*p.mCell*sum(d.qdot.*(T-Tref));

b.sorptionHeat_W = sum(heat.Q_sorption);
if isfield(p,'Q_extern_bed')
    ext = p.Q_extern_bed;
    if isscalar(ext), b.external_W = p.N*ext;
    else, b.external_W = sum(ext(:)); end
else
    b.external_W = 0;
end
b.loss_W = sum(heat.Q_wall_loss);

% The Cp-based model-consistent sensible energy rate [W]:
% d(Estore)/dt = boundary - adsTransfer + sorptionHeat + external - loss
b.net_W = b.boundary_W-b.adsTransfer_W+ ...
          b.sorptionHeat_W+b.external_W-b.loss_W;

% An algebraically distinct formulation through cell mixing plus gas
% inventory change. Agreement checks face upwinding and phase-transfer
% terms against the boundary energy ledger.
dnGas = d.F(1:N)-d.F(2:N+1)-p.mCell*d.qdot;
b.gasInventory_W = cpMolar*sum((T-Tref).*dnGas);
b.mixing_W = sum(heat.Q_adv);
b.net_cell_W = b.mixing_W+b.gasInventory_W+ ...
                b.sorptionHeat_W+b.external_W-b.loss_W;
b.ledger_identity_W = b.net_W-b.net_cell_W;

% Instantaneous thermal equation consistency (internal heat exchange and
% axial conduction should cancel when summed across all cells).
[dTdt,dTwdt] = steve_energy_rhs(T,Tw,P,d.F,d.qdot,p);
Cbed = heat.C_bed_J_K;
CwallCell = heat.C_wall_J_K;
QcondBed = sum(heat.Q_conduction);
QcondWall = sum((p.k_wall*p.A_wall/p.dz).* ...
    ([Tw(2:end);Tw(end)]-2*Tw+[Tw(1);Tw(1:end-1)]));

b.capacityRate_W = sum(Cbed.*dTdt)+sum(CwallCell.*dTwdt);
b.capacityPred_W = b.mixing_W + b.sorptionHeat_W + ...
    b.external_W - b.loss_W + QcondBed + QcondWall;
b.local_eq_identity_W = b.capacityRate_W-b.capacityPred_W;
end

function dzdt = steve_integrated_energy_audit_rhs(~,z,p)
% RHS for original adsorption model plus five independent energy meters.
% Meter order: boundary, adsorbed-gas sensible transfer, adsorption heat,
% external heating, external heat loss. Each meter integrates power [W].
base=5*p.N+2;
x=z(1:base);
dx=steve_integrated_adsorption_rhs(0,x,p);
b=steve_energy_budget_terms(x,p);
dzdt=[dx; b.boundary_W; b.adsTransfer_W; b.sorptionHeat_W; ...
      b.external_W; b.loss_W];
end

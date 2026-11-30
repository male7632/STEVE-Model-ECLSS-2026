function mu = steve_gas_viscosity(T,p)
% Approximate dry-air viscosity [Pa*s].
% Default: original constant mu for backwards compatibility.
% Optional: Sutherland law, reference at p.Tads.
if isfield(p,'tempDependentViscosity') && p.tempDependentViscosity
    S = 110.4;  % K, approximate dry-air Sutherland constant
    Tref = p.Tads;
    mu = p.muGas.*(T./Tref).^1.5.*(Tref+S)./(T+S);
else
    mu = p.muGas.*ones(size(T));
end
end

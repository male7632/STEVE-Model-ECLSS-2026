function qEq = steve_equilibrium(P, yCO2, T, p)
% Single-site Langmuir equilibrium q* in mol/kg.
% P in Pa, T in K, CO2 mole fraction dimensionless.
pCO2_kPa = P.*yCO2/1000;
b = p.b0.*exp(p.EoverR./T);
qEq = p.qMax.*(b.*pCO2_kPa)./(1+b.*pCO2_kPa);
end

function F = steve_ergun_flux(Pleft, Pright, dz, p, Tlocal)
% STEVE_ERGUN_FLUX  Signed molar flow across a bed segment [mol/s].
%
% New optional Tlocal argument makes the adsorption momentum law
% temperature aware. Omitting Tlocal preserves the legacy behavior.
% For nonuniform T, this uses mean segment properties (approximation).

if nargin<5 || isempty(Tlocal)
    Tlocal = p.Tads;
end

mu = steve_gas_viscosity(Tlocal,p);
a = p.Kvisc .* mu ./ p.A;
b = p.Kinert .* p.MWgas ./ p.A.^2;
D = (Pleft.^2-Pright.^2) ./ (2.*p.R.*Tlocal.*dz);
F = sign(D).*(2.*abs(D))./(a+sqrt(a.^2+4.*b.*abs(D)));
end

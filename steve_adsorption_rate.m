function [qdot, qEq] = steve_adsorption_rate(q, yCO2, P, T, p)
% LDF kinetics; qdot positive=adsorption, negative=desorption.
qEq  = steve_equilibrium(P, yCO2, T, p);
qdot = p.kLDF.*(qEq-q);
end

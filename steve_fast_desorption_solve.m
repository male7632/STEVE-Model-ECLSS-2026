function [tD,xD] = steve_fast_desorption_solve(xD0,pDes,tspanD,originalOptions)
% STEVE_FAST_DESORPTION_SOLVE
% Solve ONLY the 5*N physical states with the same RHS, then integrate
% the seven passive flow/energy-accounting states independently using
% the dense interpolant of the physical solution.
%
% IMPORTANT:
%   - The original mass, momentum, adsorption, and heat equations are
%     unchanged; their derivatives never depend on any of the seven meters.
%   - The seven meters are still computed by integrating their ORIGINAL
%     differential equations, not inferred from conservation identities.
%   - The full-cycle driver must enforce the ORIGINAL conservation limits
%     before saving or accepting this partitioned result.
%   - This is a numerical acceleration, not a new physical model.
%
% State layout: 5N physical variables, then seven passive counters.
N=pDes.N;
nPhysical=5*N;
assert(numel(xD0)==nPhysical+7, 'Incorrect initial desorption state length.');
assert(all(abs(xD0(nPhysical+1:end))<1e-14), ...
    'Desorption meter states must start at zero at the vacuum switch.');

% Remove the global, near-dense energy-meter rows from the stiff Jacobian.
J=steve_integrated_jpattern(N);
Jphys=J(1:nPhysical,1:nPhysical);
% The original 1e-7 physical-state tolerances were sufficient for the
% physical endpoints, but not for reconstructing a global energy integral
% to the independently imposed 1e-3 J conservation tolerance. A passive
% meter integrated from deval sees the interpolation/ODE defect between
% physical solver nodes. Tighten the PHYSICAL solve rather than inflating
% the permitted conservation residual or forcing the energy identity.
% This adjustment changes only numerical tolerances, not model physics.
physOptions=odeset(originalOptions,'JPattern',Jphys,...
    'RelTol',min(odeget(originalOptions,'RelTol',1e-7),1e-9),...
    'AbsTol',min(odeget(originalOptions,'AbsTol',1e-10),1e-12),...
    'MaxStep',min(odeget(originalOptions,'MaxStep',15),5));
fprintf('  Physical solve settings: RelTol=%.1e, MaxStep=%.3g s.\n',...
    odeget(physOptions,'RelTol'),odeget(physOptions,'MaxStep'));

fprintf('  Partitioned desorption: integrating %d physical states first.\n',nPhysical);
physicalSolution=ode15s(@physical_rhs,[tspanD(1),tspanD(end)],...
    xD0(1:nPhysical),physOptions);
physicalGrid=deval(physicalSolution,tspanD(:)')';

% Integrate the *original* seven accounting derivatives along the
% continuous solver interpolant. These integrals cannot influence the
% physical state. Tight quadrature tolerances protect the energy audit.
quadAbs=[1e-12 1e-12 1e-10 1e-10 1e-10 1e-9 1e-10];
quadOptions=odeset('RelTol',1e-11,'AbsTol',quadAbs,...
    'MaxStep',1.0,'InitialStep',0.02);
fprintf('  Partitioned desorption: integrating seven independent conservation meters.\n');
[tD,meterGrid]=ode45(@meter_rhs,tspanD(:),zeros(7,1),quadOptions);
assert(isequal(size(physicalGrid,1),size(meterGrid,1)),...
    'Desorption physical and accounting time grids differ.');
xD=[physicalGrid,meterGrid];

    function dPhysical=physical_rhs(t,x)
        % The original RHS only accepts the full state layout; the
        % seven appended zeros are unused by its physical derivatives.
        dd=steve_integrated_desorption_rhs(t,[x;zeros(7,1)],pDes);
        dPhysical=dd(1:nPhysical);
    end

    function dMeter=meter_rhs(t,~)
        state=deval(physicalSolution,t);
        dd=steve_integrated_desorption_rhs(t,[state;zeros(7,1)],pDes);
        dMeter=dd(nPhysical+1:nPhysical+7);
    end
end

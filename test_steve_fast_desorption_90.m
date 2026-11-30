function test_steve_fast_desorption_90
% TEST_STEVE_FAST_DESORPTION_90
% Compare partitioned solve against an ALREADY SAVED original N=90,
% 6 SLPM desorption result before trusting the N=360 acceleration.
% Does not rerun adsorption and does not overwrite saved model results.
root=fileparts(mfilename('fullpath'));
name='results_full_cycle_23p000W_N90_qMax5p95200_k0p02000_flow6p000SLPM';
matfile=fullfile(root,name,'integrated_full_cycle_results.mat');
assert(exist(matfile,'file')==2, ...
    ['Cannot find previous N90/6SLPM result. Place add-on in the ', ...
     'same folder as the five saved full-cycle results.']);
S=load(matfile,'results');
r=S.results;
p=r.parameters;
assert(p.N==90 && abs(p.Qstd*60000-6)<1e-7);
p.includeHeatOfAdsorption=p.includeDesorptionHeat;
p.Q_extern_bed=0;
N=p.N; base=5*N+2;
old=r.desorption_states;
xD0=old(1,:)';
J=blkdiag(steve_integrated_jpattern(N),sparse(5,5));
J(base+(1:5),1:5*N)=1;
opts=odeset('RelTol',1e-7,'AbsTol',1e-10,'MaxStep',15,'JPattern',J);

fprintf('\nTEST: partitioned vs original N=90, 6 SLPM desorption\n');
tic;
[tD,fast]=steve_fast_desorption_solve(xD0,p,r.timeDes_s,opts);
fprintf('Partitioned solve: %.2f seconds\n',toc);
assert(isequal(size(fast),size(old)) && ...
    max(abs(tD(:)-r.timeDes_s(:)))<1e-8);

qDelta=abs(mean(fast(end,2*N+1:3*N))- ...
    mean(old(end,2*N+1:3*N)));
Tdelta=max(abs(fast(end,3*N+1:5*N)-old(end,3*N+1:5*N)));
vacDelta=abs(fast(end,base-1)-old(end,base-1));
heatDelta=abs(fast(end,base+4)-old(end,base+4));

% Independently verify the Cp-based energy ledger using the already
% completed adsorption state and the new partitioned desorption meters.
e0=calc_energy(r.adsorption_states(1,:),p);
ED=calc_energy(fast,p);
bA=r.adsorption_states(:,base+1)-r.adsorption_states(:,base+2)+ ...
    r.adsorption_states(:,base+3)+r.adsorption_states(:,base+4)- ...
    r.adsorption_states(:,base+5);
bD=fast(:,base+1)-fast(:,base+2)+fast(:,base+3)+ ...
    fast(:,base+4)-fast(:,base+5);
Eres=ED-e0-bA(end)+r.vacuum_vent.gas_sensible_J-bD;
maxE=max(abs(Eres));

fprintf('Final mean q difference: %.4g mol/kg\n',qDelta);
fprintf('Max final bed/wall T difference: %.4g K\n',Tdelta);
fprintf('Vacuum CO2 exhaust difference: %.4g mol\n',vacDelta);
fprintf('Prescribed heat difference: %.4g J\n',heatDelta);
fprintf('Max independent desorption Cp residual: %.5g J\n',maxE);
assert(qDelta<1e-4 && Tdelta<0.1 && vacDelta<1e-5 && ...
       heatDelta<10 && maxE<1e-3, ...
    ['The accelerated method did not meet the original accuracy checks ',...
     'at N90. Do not run N360 until this is investigated.']);
fprintf('FAST DESORPTION N90 REFERENCE CHECK PASSED.\n');
end

function E=calc_energy(x,p)
N=p.N;
P=x(:,1:N)*p.Pscale;
T=x(:,3*N+1:4*N);
Tw=x(:,4*N+1:5*N);
ng=p.VgasCell.*P./(p.R.*T);
Cw=p.rho_wall*p.Cp_wall*p.A_wall*p.dz;
Tr=p.T_ambient;
E=sum(ng*(p.MWgas*p.Cp_g).*(T-Tr),2)+...
    p.mCell*p.Cp_z*sum(T-Tr,2)+Cw*sum(Tw-Tr,2);
end

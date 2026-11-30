function S = steve_integrated_jpattern(N)
% Local sparse Jacobian pattern for the 5N+2 coupled ODE states.
% Deliberately conservative: every nearby field is allowed to couple.
B=spdiags(ones(N,3),[-1 0 1],N,N);
S=sparse(5*N+2,5*N+2);
for r=0:4
    for c=0:4
        S(r*N+(1:N),c*N+(1:N))=B;
    end
end
% Outlet cumulative-flow derivatives depend on near-outlet states.
for block=0:4
    S(5*N+(1:2),block*N+N)=1;
end
end

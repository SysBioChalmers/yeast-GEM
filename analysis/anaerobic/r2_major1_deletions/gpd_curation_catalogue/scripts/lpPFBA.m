function [mu, x] = lpPFBA(P, lb, ub)
% max growth, then min sum |v| at that growth.
[mu, x] = lpGrowth(P, lb, ub);
if isempty(x), return; end
n = numel(lb); m = size(P.A,1);
Q.A = [P.A, sparse(m,n); speye(n), -speye(n); -speye(n), -speye(n); P.obj', sparse(1,n)];
Q.rhs = [P.rhs; zeros(2*n,1); mu*(1-1e-7)];
Q.sense = [P.sense; repmat('<',2*n,1); '>'];
Q.obj = [zeros(n,1); ones(n,1)]; Q.modelsense = 'min';
Q.lb = [lb; zeros(n,1)]; Q.ub = [ub; inf(n,1)];
prm.OutputFlag = 0;
r = gurobi(Q, prm);
if strcmp(r.status,'OPTIMAL'), x = r.x(1:n); end
end

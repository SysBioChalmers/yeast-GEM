function [mu, x] = lpGrowth(P, lb, ub)
P.lb = lb; P.ub = ub;
prm.OutputFlag = 0; prm.FeasibilityTol = 1e-9; prm.OptimalityTol = 1e-9;
r = gurobi(P, prm);
if strcmp(r.status,'OPTIMAL'), mu = r.objval; x = r.x; else, mu = 0; x = []; end
end

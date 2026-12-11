function lpTime()
initGpd();
model = applyMods(prepModel(20), classMods('T')); P = lpSetup(model); lb0 = model.lb; ub0 = model.ub;
gpd = ismember(model.rxns, {'r_0491','r_0492'});
fprintf('model %d mets x %d rxns\n', size(model.S));
[~, x] = lpPFBA(P, lb0.*~gpd, ub0.*~gpd); sup = find(abs(x) > 1e-7); fprintf('dko pFBA support %d\n', numel(sup));
k = sup(1:min(60,end));
t = tic; for i = k', lb = lb0.*~gpd; ub = ub0.*~gpd; lb(i) = 0; ub(i) = 0; lpGrowth(P, lb, ub); end
fprintf('cold default: %.1f ms/LP\n', 1000*toc(t)/numel(k));
prm.OutputFlag = 0; prm.FeasibilityTol = 1e-9; prm.OptimalityTol = 1e-9; prm.Threads = 1; prm.Method = 1;
Q = P; Q.lb = lb0.*~gpd; Q.ub = ub0.*~gpd; r0 = gurobi(Q, prm);
for pre = [1 0]
  prm.Presolve = pre * -1 + (1-pre) * 0; if pre, prm = rmfield(prm,'Presolve'); end
  t = tic; mus = zeros(numel(k),1);
  for a = 1:numel(k)
    i = k(a); Q.lb = lb0.*~gpd; Q.ub = ub0.*~gpd; Q.lb(i) = 0; Q.ub(i) = 0;
    Q.vbasis = r0.vbasis; Q.cbasis = r0.cbasis; r = gurobi(Q, prm);
    if strcmp(r.status,'OPTIMAL'), mus(a) = r.objval; end
  end
  fprintf('warm dual simplex, threads 1, presolve %s: %.1f ms/LP\n', mat2str(pre), 1000*toc(t)/numel(k));
  Q = rmfield(Q, {'vbasis','cbasis'});
end
% agreement check
d = 0; for a = 1:numel(k), i = k(a); lb = lb0.*~gpd; ub = ub0.*~gpd; lb(i) = 0; ub(i) = 0; d = max(d, abs(lpGrowth(P, lb, ub) - mus(a))); end
fprintf('max difference warm vs cold: %.2e\n', d);
end

function capacityLoo(cap)
% With aspartate kinase (r_0215) bounded at cap (default 0.27): which parts of the supported set S
% the gpd1 gpd2 lethality needs, and the smallest r_0215 flux the wild type needs at its maximal
% growth (anaerobic glucose 20, aerobic glucose 10), on 9.1.2 and on S.
if nargin < 1, cap = 0.27; end
ws = initGpd(); t = load(fullfile(ws,'gpd','supportedSet.mat')); S = t.S;
s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model; ak = strcmp(m0.rxns,'r_0215');
for b = {'9.1.2', {}; 'S', S}'
  m = applyMods(m0, b{2});
  for c = {'anaerobic', setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20); 'aerobic', setParam(m,'lb','r_1714',-10)}'
    P = lpSetup(c{2}); mu = lpGrowth(P, c{2}.lb, c{2}.ub);
    lb = c{2}.lb; lb(strcmp(c{2}.rxns,'r_2111')) = mu*(1-1e-6);
    Q = P; Q.obj = double(ak); Q.modelsense = 'min'; Q.lb = lb;
    prm.OutputFlag = 0; r = gurobi(Q, prm);
    fprintf('%-6s %-9s growth %.4f, smallest r_0215 flux at that growth %.4f (%.3f mmol per gDW)\n', b{1}, c{1}, mu, r.objval, r.objval/mu);
  end
end
m = prepModel(20); m.ub(ak) = cap; d = ismember(m.rxns, {'r_0491','r_0492'});
P = lpSetup(m);
X = {'r_0119','r_0334','r_1997','r_1700:rev','r_4784:fwd','r_4608','r_4681:fwd','r_4686:rev','r_4570:rev'};
groups = [{'T', classMods('T'); 'amino-acid symporters', t.aaMods; 'phosphoester symporters', t.phMods}; [X' X']];
a = applyMods(m, S); muS = lpGrowth(P, a.lb, a.ub); muSd = lpGrowth(P, a.lb.*~d, a.ub.*~d);
fprintf('\nr_0215 <= %.2f, anaerobic glucose 20. S: wild type %.4f, gpd1 gpd2 %.3f of wild type\n', cap, muS, muSd/muS);
fprintf('%-26s %9s %9s | %9s %9s\n', 'change', 'alone:wt', 'alone:dko', 'S w/o:wt', 'S w/o:dko');
for k = 1:size(groups,1)
  g = groups{k,2}; if ischar(g), g = {g}; end
  a = applyMods(m, g); w1 = lpGrowth(P, a.lb, a.ub); d1 = lpGrowth(P, a.lb.*~d, a.ub.*~d);
  b = applyMods(m, setdiff(S, g, 'stable')); w2 = lpGrowth(P, b.lb, b.ub); d2 = lpGrowth(P, b.lb.*~d, b.ub.*~d);
  fprintf('%-26s %9.4f %9.3f | %9.4f %9.3f\n', groups{k,1}, w1, d1/w1, w2, d2/w2);
end
fprintf('alone: the bound plus one part of S; S w/o: the bound plus S without that part. dko values are fractions of the same model''s wild type.\n');
end

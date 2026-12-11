function traceKO(mods, genes, metNames, glc)
if nargin < 4, glc = 20; end
initGpd(); m = applyMods(prepModel(glc), mods);
[mu, sol, mk] = koGrowth(m, genes, true); x = sol.x;
fprintf('KO %s with %s: growth %.4f\n', strjoin(genes,'+'), strjoin(mods,' '), mu);
for c = metNames
  for j = find(strcmpi(mk.metNames, c{1}))'
    f = full(mk.S(j,:))'.*x; idx = find(abs(f) > 1e-4);
    if isempty(idx), continue; end
    fprintf('%s[%s]:\n', c{1}, mk.comps{mk.metComps(j)});
    for i = idx', fprintf('  %+8.4f %-8s %-45s %s | %s\n', f(i), mk.rxns{i}, mk.rxnNames{i}, char(constructEquations(mk,i)), mk.grRules{i}); end
  end
end
end

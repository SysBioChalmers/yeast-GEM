function traceWT(mods, metNames, showGene)
initGpd(); m = applyMods(prepModel(20), mods);
[mu, sol] = koGrowth(m, {}, true); x = sol.x;
fprintf('WT growth %.4f with %s\n', mu, strjoin(mods,' '));
for i = find(contains(m.grRules, showGene))', fprintf('gene %s: %s %s [%g %g] flux %.4f %s\n', showGene, m.rxns{i}, m.rxnNames{i}, m.lb(i), m.ub(i), x(i), char(constructEquations(m,i))); end
for c = metNames
  for j = find(strcmpi(m.metNames, c{1}))'
    f = full(m.S(j,:))'.*x; idx = find(abs(f) > 1e-5);
    if isempty(idx), continue; end
    fprintf('%s[%s]:\n', c{1}, m.comps{m.metComps(j)});
    for i = idx', fprintf('  %+8.5f %-8s %-45s %s | %s\n', f(i), m.rxns{i}, m.rxnNames{i}, char(constructEquations(m,i)), m.grRules{i}); end
  end
end
end

function traceMets(mods, metNames)
initGpd(); m = applyMods(prepModel(19.1), mods); P = lpSetup(m);
gpd = ismember(m.rxns, {'r_0491','r_0492'});
[mu, x] = lpPFBA(P, m.lb.*~gpd, m.ub.*~gpd);
fprintf('dko %.4f with %s\n', mu, strjoin(mods,' '));
for c = metNames
  for j = find(strcmpi(m.metNames, c{1}))'
    f = full(m.S(j,:))'.*x; idx = find(abs(f) > 1e-4);
    if isempty(idx), continue; end
    fprintf('%s[%s]:\n', c{1}, m.comps{m.metComps(j)});
    for i = idx', fprintf('  %+8.4f %-8s %-45s %s | %s\n', f(i), m.rxns{i}, m.rxnNames{i}, char(constructEquations(m,i)), m.grRules{i}); end
  end
end
end

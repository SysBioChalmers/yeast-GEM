function chk()
initGpd(); m = prepModel(20); P = lpSetup(m);
g = ismember(m.rxns, {'r_0491','r_0492'});
cases = {'wt', {}, false; 'dko', {}, true; 'wt -r_2115', {'r_2115'}, false; 'wt -r_0959', {'r_0959'}, false; 'dko -r_0959', {'r_0959'}, true; 'wt -r_0959 -r_4046', {'r_0959','r_4046'}, false};
ex = {'r_1761','r_1808','r_1634','r_4659','r_1810','r_1672','r_2033','r_1639','r_1714'};
i46 = strcmp(m.rxns,'r_4046'); fprintf('r_4046 bounds %g %g\n', m.lb(i46), m.ub(i46));
for k = 1:size(cases,1)
  mm = applyMods(m, cases{k,2}); lb = mm.lb; ub = mm.ub; if cases{k,3}, lb(g) = 0; ub(g) = 0; end
  [mu, x] = lpPFBA(P, lb, ub);
  fprintf('%-20s %.4f |', cases{k,1}, mu);
  for r = ex, i = strcmp(m.rxns, r{1}); fprintf(' %s=%.2f', m.rxnNames{i}(1:min(8,end)), x(i)); end; fprintf('\n');
end
end

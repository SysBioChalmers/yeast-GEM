function traceP()
% Why blocking G6PDH (r_0466) kills gpd1 gpd2 on T: NADPH sources and the NADPH
% needs of the threonine sink, in the dko without the block and the wt with it.
initGpd();
m = applyMods(prepModel(20), classMods('T')); P = lpSetup(m); g = ismember(m.rxns, {'r_0491','r_0492'});
i66 = strcmp(m.rxns,'r_0466');
cases = {'dko (T)', m.lb.*~g, m.ub.*~g; 'wt + G6PDH blocked', m.lb.*~i66, m.ub.*~i66; 'wt (T)', m.lb, m.ub};
full_ = strcat(m.metNames, '[', m.comps(m.metComps), ']');
show = {'NADPH[c]','NADH[c]'};
ids = {'r_0215','r_0546','r_0547','r_0466','r_0889','r_4651','r_4652','r_1040','r_2115','r_0173','r_0771','r_0959'};
for k = 1:size(cases,1)
  [mu, x] = lpPFBA(P, cases{k,2}, cases{k,3});
  fprintf('\n== %s: growth %.4f\n', cases{k,1}, mu);
  for q = 1:numel(show)
    j = find(strcmp(full_, show{q})); v = full(m.S(j,:))'.*x; v(abs(v) < 1e-4) = 0;
    [~, o] = sort(-abs(v)); o = o(v(o) ~= 0);
    fprintf('%s producers/consumers (top 8):\n', show{q});
    for i = o(1:min(8,end))', fprintf('   %+8.3f %-7s %s | %s\n', v(i), m.rxns{i}, m.rxnNames{i}, m.grRules{i}); end
  end
  fprintf('selected fluxes:'); for r = ids, i = strcmp(m.rxns, r{1}); fprintf(' %s=%.3f', r{1}, x(i)); end; fprintf('\n');
  ex = {'r_1761','r_1808','r_4659','r_1810','r_1634','r_1714'};
  fprintf('exchanges:'); for r = ex, i = strcmp(m.rxns, r{1}); fprintf(' %s(%s)=%.3f', r{1}, m.rxnNames{i}(1:min(12,end)), x(i)); end; fprintf('\n');
end
i = find(strcmp(m.rxns,'r_0215')); fprintf('\nr_0215: %s | %s\n', m.rxnNames{i}, char(constructEquations(m,i)));
end

function robust(name, mods)
% dko lethality across glucose uptake rates, with RAVEN removeGenes + solveLP,
% and at fixed (chemostat) growth.
initGpd();
fprintf('== %s: %s\n', name, strjoin(mods,' '));
for glc = [2 5 10 19.1 25]
  m = applyMods(prepModel(glc), mods);
  muW = koGrowth(m, {}); muG2 = koGrowth(m, {'YOL059W'}); muD = koGrowth(m, {'YDL022W','YOL059W'});
  fprintf('  glc %5.1f  wt %.4f  gpd2 %.4f  dko %.4f\n', glc, muW, muG2, muD);
end
% chemostat: growth fixed at 0.1, minimise glucose uptake
m = applyMods(prepModel(1000), mods);
m = setParam(m, 'eq', 'r_2111', 0.1); m = setParam(m, 'obj', 'r_1714', 1);
for g = {{}, {'YDL022W','YOL059W'}}
  mm = m; if ~isempty(g{1}), mm = removeGenes(mm, g{1}); end
  s = solveLP(mm);
  if isempty(s.x), fprintf('  chemostat D=0.1 %s: infeasible\n', strjoin(g{1},'+')); else
    fprintf('  chemostat D=0.1 %s: glucose %.3f\n', strjoin(g{1},'+'), -s.x(strcmp(mm.rxns,'r_1714'))); end
end
end

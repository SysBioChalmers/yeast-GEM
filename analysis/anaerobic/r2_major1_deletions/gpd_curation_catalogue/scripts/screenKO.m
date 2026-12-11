function screenKO(bgMods, koGenes, tag, checkKOs)
% Single structural changes (block / forbid the used direction) that make the
% koGenes strain lethal (< 10% of the background wild type) while the wild type
% keeps >= 90% and each strain in checkKOs keeps its background viability class.
initGpd(); ws = initGpdWs();
model = applyMods(prepModel(20), bgMods); P = lpSetup(model); lb0 = model.lb; ub0 = model.ub;
mk = removeGenes(model, koGenes); ko = mk.lb == 0 & mk.ub == 0 & ~(lb0 == 0 & ub0 == 0);
fprintf('[%s] KO %s blocks: %s\n', tag, strjoin(koGenes,'+'), strjoin(model.rxns(ko)',' '));
cmask = cell(size(checkKOs)); cbase = zeros(size(checkKOs));
for k = 1:numel(checkKOs)
  mc = removeGenes(model, checkKOs{k}); cmask{k} = mc.lb == 0 & mc.ub == 0 & ~(lb0 == 0 & ub0 == 0);
  cbase(k) = lpGrowth(P, lb0.*~cmask{k}, ub0.*~cmask{k});
end
muW0 = lpGrowth(P, lb0, ub0);
[muK0, xk] = lpPFBA(P, lb0.*~ko, ub0.*~ko);
fprintf('[%s] background wt %.4f, KO %.4f (%.2f); checks: %s\n', tag, muW0, muK0, muK0/muW0, sprintf('%.4f ', cbase));
tol = 1e-7; n = 0;
for i = find(abs(xk) > tol & ~ismember(model.rxns, {'r_2111','r_4041'}))'
  lb = lb0; ub = ub0;
  if xk(i) > tol && lb0(i) < 0, ub(i) = 0; kind = 'noFwd';
  elseif xk(i) < -tol && ub0(i) > 0, lb(i) = 0; kind = 'noRev';
  else, lb(i) = 0; ub(i) = 0; kind = 'block'; end
  muK = lpGrowth(P, lb.*~ko, ub.*~ko);
  if muK >= 0.1*muW0, continue; end
  muW = lpGrowth(P, lb, ub);
  cg = arrayfun(@(k) lpGrowth(P, lb.*~cmask{k}, ub.*~cmask{k}), 1:numel(checkKOs));
  ok = muW >= 0.9*muW0 && all((cg >= 0.1*muW) == (cbase >= 0.1*muW0));
  n = n + 1;
  fprintf('  %s %-8s %-5s %-55s wt %.4f KO %.4f checks %s | %s | %s\n', char('*'*ok + ' '*~ok), model.rxns{i}, kind, model.rxnNames{i}, muW, muK, sprintf('%.3f ', cg), char(constructEquations(model,i)), model.grRules{i});
end
fprintf('[%s] %d changes make the KO lethal; * = wild type >= 90%% and check strains keep their class\n', tag, n);
end

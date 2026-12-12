function traceDld3()
% Where the cytosolic Dld3 variant changes the wild-type flux distribution, aerobic (glucose 10)
% and anaerobic (glucose 20), pFBA, 9.1.2 background.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model; m1 = unscreenedVariant(m0, 'dld3c');
for c = {'aerobic', 10; 'anaerobic', 20}'
  a = setParam(m0,'lb','r_1714',-c{2}); b = setParam(m1,'lb','r_1714',-c{2});
  if strcmp(c{1},'anaerobic'), a = setParam(applyEnvironment(m0,'anaerobic'),'lb','r_1714',-20); b = setParam(applyEnvironment(m1,'anaerobic'),'lb','r_1714',-20); end
  [mu0, s0] = koGrowth(a, {}, true); [mu1, s1] = koGrowth(b, {}, true);
  x0 = s0.x; x1 = s1.x(1:numel(x0));  % shared reactions come first in the variant model
  fprintf('%s: growth %.4f -> %.4f; cytosolic Dld3 %.3f\n', c{1}, mu0, mu1, s1.x(strcmp(b.rxns,'test_v_dld3c')));
  dv = x1 - x0; [~, o] = sort(-abs(dv));
  for i = o(1:25)', fprintf('  %-7s %8.3f -> %8.3f  %-50s %s\n', a.rxns{i}, x0(i), x1(i), a.rxnNames{i}, char(constructEquations(a, i))); end
end
end

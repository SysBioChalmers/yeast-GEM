function capSweep(bgMods, rxn, caps)
initGpd(); m0 = applyMods(prepModel(19.1), bgMods);
i = strcmp(m0.rxns, rxn);
gpd = ismember(m0.rxns, {'r_0491','r_0492'});
P = lpSetup(m0); muRef = lpGrowth(P, prepModel(19.1).lb, prepModel(19.1).ub);
fprintf('cap sweep on %s, background %s\n', rxn, strjoin(bgMods,' '));
for c = caps
  ub = m0.ub; ub(i) = c;
  muW = lpGrowth(P, m0.lb, ub); muD = lpGrowth(P, m0.lb.*~gpd, ub.*~gpd);
  fprintf('  cap %7.3f  wt %.4f  dko %.4f  dko/wt %.3f\n', c, muW, muD, muD/muRef);
end
end

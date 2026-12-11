function supportedLoo()
% Which part of the supported set S lowers anaerobic wild-type growth, and which raises
% the double knockout's Hom6/propanol flux.
initGpd(); s = load(fullfile(initGpdWs(),'gpd','supportedSet.mat')); S = s.S;
m0 = prepModel(20); d = ismember(m0.rxns, {'r_0491','r_0492'});
P = lpSetup(m0); mu0 = lpGrowth(P, m0.lb, m0.ub);
X = {'r_0119','r_0334','r_1997','r_1700:rev','r_4784:fwd','r_4608','r_4681:fwd','r_4686:rev','r_4570:rev'};
groups = [{'T', classMods('T'); 'amino-acid symporters', s.aaMods; 'phosphoester symporters', s.phMods}; [X' X']];
fprintf('%-26s %9s %9s %9s\n', 'change', 'alone', 'S without', 'dko S w/o');
for k = 1:size(groups,1)
  g = groups{k,2}; if ischar(g), g = {g}; end
  a = applyMods(m0, g); muA = lpGrowth(P, a.lb, a.ub);
  b = applyMods(m0, setdiff(S, g, 'stable')); muB = lpGrowth(P, b.lb, b.ub); muD = lpGrowth(P, b.lb.*~d, b.ub.*~d);
  fprintf('%-26s %9.4f %9.4f %9.4f\n', groups{k,1}, muA/mu0, muB/mu0, muD/muB);
end
a = applyMods(m0, S); [muS, x] = lpPFBA(P, a.lb, a.ub); [~, x0] = lpPFBA(P, m0.lb, m0.ub);
fprintf('S: wt %.4f (%.3f of 9.1.2)\n', muS, muS/mu0);
dv = x - x0; [~, o] = sort(-abs(dv)); fprintf('largest wild-type flux changes, S vs 9.1.2:\n');
for i = o(1:12)', fprintf('  %-7s %8.3f -> %8.3f  %s\n', m0.rxns{i}, x0(i), x(i), m0.rxnNames{i}); end
end

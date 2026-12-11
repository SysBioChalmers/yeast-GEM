function traceYKL()
% Why YKL103C (Ape1) is lethal in anaerobic minimal medium with the supported set S.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); t = load(fullfile(ws,'gpd','supportedSet.mat'));
m = applyMods(s.model, t.S); an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
r = find(contains(an.grRules,'YKL103C'));
for i = r', fprintf('%s [%g %g] %s | %s\n', an.rxns{i}, an.lb(i), an.ub(i), an.rxnNames{i}, char(constructEquations(an, i))); end
fprintf('wt %.4f, ykl103c %.4f\n', koGrowth(an,{}), koGrowth(an,{'YKL103C'}));
% one change of S at a time put back, with YKL103C deleted
base = setParam(applyEnvironment(s.model,'anaerobic'),'lb','r_1714',-20);
groups = {'amino-acid symporters', t.aaMods; 'phosphoester symporters', t.phMods; 'T', classMods('T')};
for k = 1:size(groups,1)
  a = setParam(applyEnvironment(applyMods(s.model, setdiff(t.S, groups{k,2}, 'stable')),'anaerobic'),'lb','r_1714',-20);
  fprintf('S without %-24s ykl103c %.4f\n', groups{k,1}, koGrowth(a,{'YKL103C'}));
end
for j = 1:numel(t.aaMods)
  a = setParam(applyEnvironment(applyMods(s.model, setdiff(t.S, t.aaMods(j), 'stable')),'anaerobic'),'lb','r_1714',-20);
  g = koGrowth(a,{'YKL103C'}); if g > 1e-3, fprintf('  restoring %s alone rescues: %.4f\n', t.aaMods{j}, g); end
end
fprintf('9.1.2 ykl103c %.4f\n', koGrowth(base,{'YKL103C'}));
end

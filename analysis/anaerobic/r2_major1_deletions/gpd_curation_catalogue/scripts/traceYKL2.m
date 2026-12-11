function traceYKL2()
% Which Ape1 direction and dipeptide route the supported set S uses anaerobically.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); t = load(fullfile(ws,'gpd','supportedSet.mat'));
an = setParam(applyEnvironment(applyMods(s.model, t.S),'anaerobic'),'lb','r_1714',-20);
[mu, sol] = koGrowth(an, {}, true); x = sol.x;
dp = find(contains(an.metNames,{'Ala-Gly','Ala-Leu','Met-Ala'}));
r = find(any(an.S(dp,:),1) | contains(an.grRules,'YKL103C')');
fprintf('S anaerobic wt %.4f; fluxes touching Ala-Gly, Ala-Leu, Met-Ala or Ape1:\n', mu);
for i = r, if abs(x(i)) > 1e-6, fprintf('  %-7s %8.4f [%g %g] %s | %s\n', an.rxns{i}, x(i), an.lb(i), an.ub(i), an.rxnNames{i}, char(constructEquations(an, i))); end, end
fprintf('glycine r_1810 %.4f, alanine r_1873 %.4f\n', x(strcmp(an.rxns,'r_1810')), x(strcmp(an.rxns,'r_1873')));
b = an; b.lb(ismember(b.rxns,{'r_4203','r_4204'})) = 0;   % Ape1 hydrolysis only
fprintf('S with Ape1 hydrolysis-only: wt %.4f\n', koGrowth(b,{}));
end

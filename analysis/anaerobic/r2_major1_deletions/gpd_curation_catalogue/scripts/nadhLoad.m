function nadhLoad()
% Redox load of the anaerobic gpd1 gpd2 knockout on T. With the Hom6 NADH step (r_0546) blocked
% and an artificial cytosolic NADH sink added, the minimal sink flux is computed at fixed growth.
% Also computes the maximal ATP maintenance flux at zero growth with the escape closed.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model; d = {'YDL022W','YOL059W'};
mT = applyMods(m0, classMods('T'));
an = setParam(applyEnvironment(mT,'anaerobic'),'lb','r_1714',-20); w0 = koGrowth(an, {});
[~, sw] = koGrowth(an, {}, true);
fprintf('anaerobic wild type: growth %.4f, glycerol exchange %.3f, ethanol exchange %.3f\n', w0, sw.x(strcmp(an.rxns,'r_1808')), sw.x(strcmp(an.rxns,'r_1761')));
ic = find(strcmp(an.compNames,'cytoplasm'),1);
nadh = find(strcmp(an.metNames,'NADH') & an.metComps==ic); nad = find(strcmp(an.metNames,'NAD') & an.metComps==ic); hp = find(strcmp(an.metNames,'H+') & an.metComps==ic);
R = struct(); R.rxns = {'NADH_SINK'}; R.rxnNames = {'artificial cytosolic NADH sink'};
R.equations = {[an.mets{nadh} ' => ' an.mets{nad} ' + ' an.mets{hp}]}; R.lb = 0; R.ub = 1000; R.c = 0;
as = applyMods(addRxns(an, R, 1, '', false), {'r_0546'});
iS = strcmp(as.rxns,'NADH_SINK'); iG = strcmp(as.rxns,'r_2111');
for nm = {'dko','wt'}
  m = as; if strcmp(nm{1},'dko'), m = removeGenes(m, d); end
  free = m; free.c(:) = 0; free.c(iG) = 1; sf = solveLP(free,0);
  fprintf('%s, escape closed, free sink: maximal growth / wild type %.3f\n', nm{1}, sf.x(iG)/w0);
  fprintf('  growth/wt   sink flux needed   sink per growth rate (mmol/gDW per 1/h)\n');
  for f = [0.05 0.1 0.25 0.5 0.75 0.95]
    k = m; k.lb(iG) = f*w0; k.ub(iG) = f*w0; k.c(:) = 0; k.c(iS) = -1; sol = solveLP(k,0);
    if isempty(sol.x), fprintf('  %5.2f  infeasible\n', f); else, fprintf('  %5.2f  %8.3f  %8.2f\n', f, sol.x(iS), sol.x(iS)/(f*w0)); end
  end
end
cl = applyMods(an, {'r_0546'});
for nm = {'wt','dko'}
  m = cl; if strcmp(nm{1},'dko'), m = removeGenes(m, d); end
  m.lb(strcmp(m.rxns,'r_2111')) = 0; m.ub(strcmp(m.rxns,'r_2111')) = 0;
  ia = strcmp(m.rxns,'r_4046'); m.lb(ia) = 0; m.ub(ia) = 1000; m.c(:) = 0; m.c(ia) = 1;
  sol = solveLP(m,0);
  fprintf('%s, zero growth, escape closed: maximal ATP maintenance flux %.2f, ethanol %.2f, glucose uptake %.2f\n', nm{1}, sol.x(ia), sol.x(strcmp(m.rxns,'r_1761')), -sol.x(strcmp(m.rxns,'r_1714')));
end
end

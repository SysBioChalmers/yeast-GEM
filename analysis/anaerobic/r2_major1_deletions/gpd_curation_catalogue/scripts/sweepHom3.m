function sweepHom3()
% Growth of the anaerobic gpd1 gpd2 knockout on T against an upper bound on r_0215 (Hom3),
% as a fraction of the anaerobic wild type without the bound. Also lists the anaerobic and
% aerobic wild type with the same bound.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model; d = {'YDL022W','YOL059W'};
mT = applyMods(m0, classMods('T'));
an = setParam(applyEnvironment(mT,'anaerobic'),'lb','r_1714',-20); w0 = koGrowth(an, {});
aer = setParam(mT,'lb','r_1714',-10); a0 = koGrowth(aer, {});
fprintf('bound  wt/wt0  dko/wt0  dko/wt  dko(1/h)  aerobic wt/wt0\n');
for b = [3.1 2 1.8 1.54 1.5 1.32 1.07 1.06 0.9 0.8 0.7 0.6 0.5 0.4 0.36 0.3 0.27 0.2 0.14]
  a = an; a.ub(strcmp(a.rxns,'r_0215')) = b; w = koGrowth(a, {}); k = koGrowth(a, d);
  x = aer; x.ub(strcmp(x.rxns,'r_0215')) = b; wa = koGrowth(x, {});
  fprintf('%5.2f  %6.3f  %7.3f  %6.3f  %8.4f  %6.3f\n', b, w/w0, k/w0, k/w, k, wa/a0);
end
end

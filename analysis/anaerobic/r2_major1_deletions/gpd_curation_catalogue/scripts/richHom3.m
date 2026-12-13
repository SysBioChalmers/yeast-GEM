function richHom3()
% Anaerobic gpd1 gpd2 knockout on T in minimal and in complete (Y7, 20 amino acids) medium,
% against an upper bound on r_0215 (Hom3). Growth is given as a fraction of the anaerobic
% wild type in the same medium without the bound.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model; d = {'YDL022W','YOL059W'};
mT = applyMods(m0, classMods('T'));
media = {'minimal', setParam(applyEnvironment(mT,'anaerobic'),'lb','r_1714',-20); ...
         'complete', setParam(applyEnvironment(completeY7(mT),'anaerobic'),'lb','r_1714',-20)};
for i = 1:2
  an = media{i,2}; w0 = koGrowth(an, {});
  fprintf('%s medium: wild type %.4f 1/h\n', media{i,1}, w0);
  fprintf('  bound   wt/wt0   dko/wt0   dko(1/h)   Hom3 flux dko\n');
  for b = [Inf 1.07 0.6 0.4 0.2 0.1 0.05 0]
    a = an; if isfinite(b), a.ub(strcmp(a.rxns,'r_0215')) = b; end
    w = koGrowth(a, {}); [k, sol, mk] = koGrowth(a, d, true);
    h = 0; if ~isempty(sol.x), h = sol.x(strcmp(mk.rxns,'r_0215')); end
    fprintf('  %5.2f  %6.3f  %7.3f  %8.4f  %8.3f\n', b, w/w0, k/w0, k, h);
  end
end
end

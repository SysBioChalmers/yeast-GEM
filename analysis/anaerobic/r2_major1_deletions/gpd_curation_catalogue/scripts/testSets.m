function testSets(sets, glc)
if nargin < 2, glc = 19.1; end
initGpd();
base = prepModel(glc);
P0 = lpSetup(base); muRef = lpGrowth(P0, base.lb, base.ub);
show = {'r_1808','r_1761','r_4659','r_1810','r_2056','r_1654'};
fprintf('%-34s %7s %7s %7s %7s %6s | wt: %s\n', 'set', 'wt','gpd1','gpd2','dko','dko/wt', strjoin(show,' '));
for s = 1:size(sets,1)
  m = applyMods(base, sets{s,2}); P = lpSetup(m);
  gpd = ismember(m.rxns, {'r_0491','r_0492'}); g2 = strcmp(m.rxns,'r_0492');
  [muW, xw] = lpPFBA(P, m.lb, m.ub);
  muG1 = muW;  % gpd1 deletion leaves r_0491 (Gpd2) and r_0492
  muG2 = lpGrowth(P, m.lb.*~g2, m.ub.*~g2);
  [muD, xd] = lpPFBA(P, m.lb.*~gpd, m.ub.*~gpd);
  v = zeros(1,numel(show)); if ~isempty(xw), [~,ii] = ismember(show, m.rxns); v = xw(ii)'; end
  fprintf('%-34s %7.4f %7.4f %7.4f %7.4f %6.3f | %s\n', sets{s,1}, muW, muG1, muG2, muD, muD/muRef, sprintf('%7.3f', v));
  if muD > 0.05*muRef && ~isempty(xd)
    exI = find(contains(m.rxnNames,' exchange')); d = xd(exI) - xw(exI)*muD/muW;
    [~,o] = sort(d,'descend'); o = o(1:3);
    fprintf('%34s   dko top extra products: %s\n', '', strjoin(arrayfun(@(k) sprintf('%s %s %.2f', m.rxns{exI(k)}, m.rxnNames{exI(k)}, xd(exI(k))), o, 'uni', 0), '; '));
  end
end
end

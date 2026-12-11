function chainStep(mods, nshow)
if nargin < 2, nshow = 15; end
initGpd();
model = applyMods(prepModel(19.1), mods);
fprintf('mods: %s\n', strjoin(mods, ' '));
kos = {'wt',{}; 'gpd1',{'YDL022W'}; 'gpd2',{'YOL059W'}; 'dko',{'YDL022W','YOL059W'}};
for k=1:4
  [mu(k), sol{k}] = koGrowth(model, kos{k,2}, true); %#ok<AGROW>
end
fprintf('GROWTH wt %.4f gpd1 %.4f gpd2 %.4f dko %.4f (dko/wt %.3f)\n', mu, mu(4)/mu(1));
if isempty(sol{4}.x) || mu(4) < 1e-6, return; end
xw = sol{1}.x; xd = sol{4}.x; r = mu(4)/mu(1);
exIdx = find(contains(model.rxnNames,' exchange'));
fprintf('exchanges dko vs wt:\n');
for i = exIdx'
  if abs(xd(i)-xw(i)*r) > 0.02
    fprintf('  %-8s %-40s wt %9.4f dko %9.4f\n', model.rxns{i}, model.rxnNames{i}, xw(i), xd(i));
  end
end
for c = {'NADH','NADPH','FADH2','FMNH2'}
  for j = find(strcmpi(model.metNames, c{1}))'
    s = full(model.S(j,:))';
    pw = s.*xw*r; pd = s.*xd; d = pd - pw;
    if max(abs(d)) < 0.02, continue; end
    [~,o] = sort(d,'ascend');   % more consumption in dko
    fprintf('%s[%s] consumers up in dko:\n', c{1}, model.comps{model.metComps(j)});
    for q = o(1:nshow)'
      if d(q) > -0.02, break; end
      fprintf('  %-8s %-50s wt %8.4f dko %8.4f %s | %s\n', model.rxns{q}, model.rxnNames{q}, pw(q), pd(q), char(constructEquations(model,q)), model.grRules{q});
    end
  end
end
end

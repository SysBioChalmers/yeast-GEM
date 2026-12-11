initGpd();
model = prepModel(19.1);
kos = {'wt',{}; 'gpd1',{'YDL022W'}; 'gpd2',{'YOL059W'}; 'gpd1 gpd2',{'YDL022W','YOL059W'}};
for k=1:4
  [mu(k), sol{k}, mm{k}] = koGrowth(model, kos{k,2}, true); %#ok<SAGROW>
  fprintf('%-10s growth %.4f\n', kos{k,1}, mu(k));
end
xw = sol{1}.x; xd = sol{4}.x;
exIdx = find(contains(model.rxnNames,' exchange'));
fprintf('\nExchange fluxes, |wt - dko| > 0.005 (pFBA)\n');
for i = exIdx'
  if abs(xw(i)-xd(i)) > 0.005 || (abs(xd(i))>0.005 && abs(xw(i))<1e-6)
    fprintf('  %-8s %-40s wt %9.4f dko %9.4f\n', model.rxns{i}, model.rxnNames{i}, xw(i), xd(i));
  end
end
% redox carriers
carr = {'NADH','NADPH','FADH2','ubiquinol-6','NAD','NADP'};
for c = {'NADH','NADPH','FADH2','ubiquinol-6'}
  mi = find(strcmpi(model.metNames, c{1}));
  for j = mi'
    comp = model.comps{model.metComps(j)};
    pw = full(model.S(j,:))'.*xw; pd = full(model.S(j,:))'.*xd;
    d = pd - pw;
    [~,o] = sort(abs(d),'descend');
    fprintf('\n%s[%s]: wt total produced %.3f, dko %.3f. Largest changes:\n', c{1}, comp, sum(pw(pw>0)), sum(pd(pd>0)));
    for r = o(1:12)'
      if abs(d(r)) < 1e-3, break; end
      fprintf('  %-8s %-55s wt %8.4f dko %8.4f  %s\n', model.rxns{r}, model.rxnNames{r}, pw(r), pd(r), char(constructEquations(model,r)));
    end
  end
end
% all reactions whose flux changed most (normalised to growth)
fprintf('\nInternal reactions with largest change (dko - wt*mu_d/mu_w):\n');
d = xd - xw*mu(4)/mu(1);
[~,o] = sort(abs(d),'descend');
for r = o(1:60)'
  fprintf('  %-8s %-55s wt %8.4f dko %8.4f  %s | %s\n', model.rxns{r}, model.rxnNames{r}, xw(r), xd(r), char(constructEquations(model,r)), model.grRules{r});
end
save(fullfile(initGpdWs(),'gpd','sinks.mat'),'xw','xd','mu');

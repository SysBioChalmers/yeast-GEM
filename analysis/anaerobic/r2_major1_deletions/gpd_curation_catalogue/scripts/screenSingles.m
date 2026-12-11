function screenSingles(bgMods, tag)
% Single changes on a background: block, forward only, reverse only.
% Tests only changes that remove flux the dko optimum uses.
initGpd(); ws = initGpdWs();
model = applyMods(prepModel(19.1), bgMods);
P = lpSetup(model);
lb0 = model.lb; ub0 = model.ub;
gpd = ismember(model.rxns, {'r_0491','r_0492'}); g2 = strcmp(model.rxns,'r_0492');
muBase = lpGrowth(P, lb0, ub0);
[muD0, xd] = lpPFBA(P, lb0.*~gpd, ub0.*~gpd);
fprintf('[%s] background %s: wt %.4f dko %.4f\n', tag, strjoin(bgMods,' '), muBase, muD0);
tol = 1e-7; out = {};
cand = find(abs(xd) > tol & ~strcmp(model.rxns,'r_2111') & ~strcmp(model.rxns,'r_4041'));
tic;
for i = cand'
  kinds = {};
  kinds{end+1} = 'block';
  if xd(i) > tol && lb0(i) < 0, kinds{end+1} = 'rev'; end   % forbid forward
  if xd(i) < -tol && ub0(i) > 0, kinds{end+1} = 'fwd'; end  % forbid reverse
  for k = kinds
    lb = lb0; ub = ub0;
    switch k{1}
      case 'block', lb(i) = 0; ub(i) = 0;
      case 'fwd', lb(i) = 0;
      case 'rev', ub(i) = 0;
    end
    if strcmp(k{1},'block') && numel(kinds) > 1, continue; end  % block = union of both, only for irreversible use
    muD = lpGrowth(P, lb.*~gpd, ub.*~gpd);
    if muD < 0.05*muBase
      muW = lpGrowth(P, lb, ub); muG2 = lpGrowth(P, lb.*~g2, ub.*~g2);
      out(end+1,:) = {model.rxns{i}, k{1}, model.rxnNames{i}, muW, muG2, muD, xd(i), char(constructEquations(model,i)), model.grRules{i}}; %#ok<AGROW>
    end
  end
end
fprintf('[%s] %d candidate reactions screened in %.0f s, %d hits (dko < 5%% wt)\n', tag, numel(cand), toc, size(out,1));
for r = 1:size(out,1)
  fprintf('  %-8s %-5s %-50s wt %.4f gpd2 %.4f dko %.4f (dko flux %.3f) %s | %s\n', out{r,:});
end
save(fullfile(ws,'gpd',['singles_' tag '.mat']), 'out', 'bgMods');
end

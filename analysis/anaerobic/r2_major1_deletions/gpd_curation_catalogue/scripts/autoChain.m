function autoChain(mods, maxSteps)
% Repeatedly block the exchange the dko uses most beyond the wild type.
if nargin < 2, maxSteps = 25; end
initGpd();
base = prepModel(19.1);
skip = {'r_1714','r_1761','r_1672','r_2100','r_1832','r_1654','r_2111','r_1808','r_1992'};
for step = 1:maxSteps
  model = applyMods(base, mods);
  [muw, sw] = koGrowth(model, {}, true);
  [mud, sd] = koGrowth(model, {'YDL022W','YOL059W'}, true);
  [mu2] = koGrowth(model, {'YOL059W'});
  fprintf('step %2d  wt %.4f gpd2 %.4f dko %.4f (%.3f) | %s\n', step, muw, mu2, mud, mud/muw, strjoin(mods,' '));
  if mud < 0.01*muw || isempty(sd.x), fprintf('dko not viable\n'); break; end
  exIdx = find(contains(model.rxnNames,' exchange') & ~ismember(model.rxns, skip));
  d = sd.x(exIdx) - sw.x(exIdx)*mud/muw;
  [dm, o] = max(d);
  if dm < 0.01, fprintf('no new product exchange; largest internal changes needed\n'); break; end
  i = exIdx(o);
  fprintf('         -> block %s %s (dko %.3f, wt %.3f)\n', model.rxns{i}, model.rxnNames{i}, sd.x(i), sw.x(i));
  mods{end+1} = [model.rxns{i} ':ub=' num2str(max(sw.x(i),0)*1.0001 + 0*1e-6)]; %#ok<AGROW>
end
end

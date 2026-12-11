function mergePairs()
% Merge worker output, drop duplicate unordered pairs, label each change.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m = s.model;
f = dir(fullfile(ws,'gpd','pairs2','w*.tsv')); T = [];
for k = 1:numel(f)
  t = readtable(fullfile(f(k).folder, f(k).name), 'FileType','text','Delimiter','\t','TextType','char');
  T = [T; t]; %#ok<AGROW>
end
if isempty(T), fprintf('no hits\n'); return; end
key = cell(height(T),1);
for i = 1:height(T)
  a = sprintf('%s:%s', T.rxn1{i}, T.change1{i}); b = sprintf('%s:%s', T.rxn2{i}, T.change2{i});
  if strcmp(T.rxn1{i}, T.rxn2{i}), key{i} = sprintf('%s:block', T.rxn1{i});
  elseif isempty(T.rxn2{i}), key{i} = a;
  else, key{i} = strjoin(sort({a,b}), ' + '); end
end
[~, u] = unique(key, 'stable'); T = T(u,:); key = key(u);
fprintf('%d unique change sets\n', height(T));
lab = @(r) label(m, r);
[~, o] = sort(T.wt, 'descend'); T = T(o,:); key = key(o);
for i = 1:height(T)
  fprintf('%-34s wt %.4f dko %.4f gpd1 %.4f gpd2 %.4f\n', key{i}, T.wt(i), T.dko(i), T.gpd1(i), T.gpd2(i));
end
fprintf('\nreactions involved:\n');
r = unique([T.rxn1; T.rxn2(~cellfun(@isempty, T.rxn2))]);
for i = 1:numel(r), fprintf('  %s\n', lab(r{i})); end
end
function s = label(m, r)
i = find(strcmp(m.rxns, r));
eq = char(constructEquations(m, i)); flag = '';
if contains(eq, '[e]'), flag = [flag ' EXTRACELLULAR']; end
if isempty(m.grRules{i}), flag = [flag ' NO-GENE']; end
s = sprintf('%-7s [%g %g]%s %s | %s | %s', r, m.lb(i), m.ub(i), flag, m.rxnNames{i}, eq, m.grRules{i});
end

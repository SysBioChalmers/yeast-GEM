function showRxns(pattern)
initGpd(); model = prepModel(19.1);
for p = pattern
  idx = find(~cellfun(@isempty, regexpi(model.rxnNames, p{1})) | ~cellfun(@isempty, regexp(model.grRules, p{1})) | strcmp(model.rxns,p{1}));
  for i = idx', fprintf('%-8s %-55s [%g %g] %s | %s\n', model.rxns{i}, model.rxnNames{i}, model.lb(i), model.ub(i), char(constructEquations(model,i)), model.grRules{i}); end
  fprintf('--\n');
end
end

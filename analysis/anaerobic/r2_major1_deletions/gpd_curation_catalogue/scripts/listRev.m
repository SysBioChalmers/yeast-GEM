function listRev(pattern)
initGpd(); m = prepModel(19.1);
idx = find(~cellfun(@isempty, regexpi(m.rxnNames, pattern)) & m.lb < 0 & m.ub > 0);
for i = idx', fprintf('%-8s %-50s [%g %g] %s | %s\n', m.rxns{i}, m.rxnNames{i}, m.lb(i), m.ub(i), char(constructEquations(m,i)), m.grRules{i}); end
end

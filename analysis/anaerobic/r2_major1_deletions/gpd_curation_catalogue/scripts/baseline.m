ws = initGpd();
yg = fullfile(ws,'ygem912');
model = loadYeastYaml(fullfile(yg,'model','yeast-GEM.yml'));
fprintf('model id %s, %d rxns, %d mets, %d genes\n', model.id, numel(model.rxns), numel(model.mets), numel(model.genes));
save(fullfile(ws,'gpd','m912aer.mat'),'model');
model = applyEnvironment(model,'anaerobic');
save(fullfile(ws,'gpd','m912an.mat'),'model');
ex = {'r_1714','r_1808','r_1761','r_1672','r_1654','r_1992','r_4041','r_2111','r_4046'};
for k=1:numel(ex), i=find(strcmp(model.rxns,ex{k})); fprintf('%s %-30s lb %g ub %g\n', ex{k}, model.rxnNames{i}, model.lb(i), model.ub(i)); end
fprintf('objective: %s\n', strjoin(model.rxns(model.c~=0),','));
g = {'YDL022W','YOL059W'};
for k=1:2
  idx = find(contains(model.grRules, g{k}));
  for i=idx', fprintf('%s: %s %s [%g %g] %s | %s\n', g{k}, model.rxns{i}, model.rxnNames{i}, model.lb(i), model.ub(i), char(constructEquations(model,i)), model.grRules{i}); end
end

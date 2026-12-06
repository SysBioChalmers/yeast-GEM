function protonDiffusion
% protonDiffusion  Proton diffusion and leak reactions of Yeast9.1.2: which exist, which
%   carry flux in the anaerobic Sjoberg simulation (pFBA, glucose 23), and what changes
%   when they are blocked: predictions of the manuscript benchmarks, gene essentiality
%   and the number of reactions that can still carry flux.
paths = setupStudy('3.0.0-rc1');
cd(fullfile(paths.yeast, 'code', 'otherChanges'));
base = loadTaggedModel(paths.yeast, 'dev');
isDiff = contains(base.rxnNames, {'H+ diffusion', 'proton leak'});
ids = base.rxns(isDiff);
fprintf('%d proton diffusion and leak reactions\n', numel(ids));
h = find(strcmp(base.mets, 'H+') | startsWith(base.metNames, 'H+'));
for i = find(isDiff)'
    mets = base.mets(base.S(:,i) ~= 0);
    comps = base.comps(base.metComps(base.S(:,i) ~= 0));
    fprintf('  %s %-14s lb %6g ub %6g  %s\n', base.rxns{i}, base.rxnNames{i}, base.lb(i), base.ub(i), strjoin(strcat(mets, '[', comps, ']'), ' '));
end
% flux in the anaerobic simulation
an = applyYeastCondition(base, 'anaerobic');
an = setParam(an, 'eq', 'r_1714', -23);
s = solveLP(an, 1);
fprintf('anaerobic pFBA, growth %.4f; flux through diffusion reactions:\n', s.x(strcmp(an.rxns, 'r_4041')));
for i = find(isDiff)', fprintf('  %s %.4g\n', base.rxns{i}, s.x(i)); end
% blocked
blocked = base;
blocked.lb(isDiff) = 0; blocked.ub(isDiff) = 0;
sets = {'Yeast9.1.2', base; 'diffusion and leak reactions blocked', blocked};
for k = 1:size(sets,1)
    m = sets{k,2};
    fprintf('\n== %s\n', sets{k,1});
    vals = benchmarks(m);
    fprintf('anaerobic Sjoberg: growth %.4f glycerol %.3f ethanol %.3f CO2 %.3f\n', vals(4), vals(1), vals(2), vals(3));
    fprintf('13C fluxes: R2 %.4f, mean relative error %.4f\n', vals(5), vals(6));
    fprintf('chemostat growth: R2 %.4f, mean relative error %.4f\n', vals(7), vals(8));
    ae = setParam(m, 'obj', 'r_4041', 1); ae = setParam(ae, 'lb', 'r_1714', -10);
    sa = solveLP(ae); fprintf('aerobic minimal glucose growth %.4f\n', -sa.f);
    cd(fullfile(paths.yeast, 'code', 'modelTests'));
    [acc, tp, tn, fn, fp] = essentialGenes(m, false);
    cd(fullfile(paths.yeast, 'code', 'otherChanges'));
    fprintf('gene essentiality accuracy %.4f (TP %d TN %d FP %d FN %d)\n', acc, numel(tp), numel(tn), numel(fp), numel(fn));
end
end

function vals = benchmarks(model)
modelAn = applyYeastCondition(model, 'anaerobic');
sim = sjobergSim(modelAn);
figure('Visible','off'); [R2f, mref] = fluxPredSim(modelAn); close all
figure('Visible','off'); [~, e, m] = growthNewSim(model, false); close all
obs = double(e(:,4)); pred = m(:,4);
R2g = 1 - sum((obs-pred).^2)/sum((obs-mean(obs)).^2);
rel = abs(pred-obs)./obs;
vals = [sim(1) sim(2) sim(3) sim(4) R2f mref R2g mean(rel)];
end

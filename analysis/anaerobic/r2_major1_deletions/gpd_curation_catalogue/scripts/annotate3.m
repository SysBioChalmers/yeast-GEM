function annotate3(bg)
% Merge the widened screen for background bg ('base' or 'T'), keep minimal change
% sets, annotate them and write catalogue_<bg>.tsv; also list the GPR route.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat'));
if strcmp(bg,'T'), bm = classMods('T'); else, bm = {}; end
an = applyMods(prepModel(20), bm); aer = setParam(applyMods(s.model, bm), 'lb', 'r_1714', -10);
base = prepModel(20);
assert(isequal(an.rxns, aer.rxns) && isequal(an.rxns, base.rxns));
Pa = lpSetup(an); Pr = lpSetup(aer); Pb = lpSetup(base);
g = {'YDL022W','YOL059W'};
dm = @(m) koMask(m, g); g2m = @(m) koMask(m, {'YOL059W'});
mA = dm(an); mR = dm(aer); mB = dm(base); m2 = g2m(an); m2b = g2m(base);
mu0 = lpGrowth(Pa, an.lb, an.ub); muR0 = lpGrowth(Pr, aer.lb, aer.ub); muB0 = lpGrowth(Pb, base.lb, base.ub);
f = dir(fullfile(ws,'gpd','pairs3',bg,'w*.tsv')); T = [];
for k = 1:numel(f)
  t = readtable(fullfile(f(k).folder,f(k).name),'FileType','text','Delimiter','\t','TextType','char');
  if ~isempty(t), T = [T; t]; end %#ok<AGROW>
end
% normalise to change lists
sets = {};
for i = 1:height(T)
  if isempty(T.rxn2{i}), c = {[T.rxn1{i} ':' T.change1{i}]};
  elseif strcmp(T.rxn1{i}, T.rxn2{i}), c = {[T.rxn1{i} ':block']};
  else, c = sort({[T.rxn1{i} ':' T.change1{i}], [T.rxn2{i} ':' T.change2{i}]}); end
  sets{end+1,1} = c; %#ok<AGROW>
end
keys = cellfun(@(c) strjoin(c,' + '), sets, 'uni', 0);
[~, u] = unique(keys, 'stable'); sets = sets(u); keys = keys(u);
single = sets(cellfun(@numel, sets) == 1); single = [single{:}];
minimal = true(numel(sets),1);
for i = 1:numel(sets)
  if numel(sets{i}) < 2, continue; end
  for c = sets{i}
    [r, t] = strtok(c{1}, ':'); t = t(2:end);
    if any(strcmp(single, c{1})) || (strcmp(t,'block') && any(startsWith(single, [r ':'])))
      minimal(i) = false; end
  end
end
fprintf('[%s] %d unique change sets, %d minimal\n', bg, numel(sets), nnz(minimal));
sets = sets(minimal); keys = keys(minimal);
fid = fopen(fullfile(ws,'gpd',sprintf('catalogue_%s.tsv',bg)),'w');
fprintf(fid, 'background\tset\tn\twt_an\tdko_an\tgpd1_an\tgpd2_an\twt_aer\tdko_aer\tworks_on_912\tchange1\tcategory1\tgenes1\tname1\tequation1\tchange2\tcategory2\tgenes2\tname2\tequation2\n');
for i = 1:numel(sets)
  [lb, ub] = applySet(an, an.lb, an.ub, sets{i}); [lbR, ubR] = applySet(aer, aer.lb, aer.ub, sets{i});
  w = lpGrowth(Pa, lb, ub); d = lpGrowth(Pa, lb.*~mA, ub.*~mA); x2 = lpGrowth(Pa, lb.*~m2, ub.*~m2);
  wr = lpGrowth(Pr, lbR, ubR); dr = lpGrowth(Pr, lbR.*~mR, ubR.*~mR);
  ob = '';
  if strcmp(bg,'T')
    [lbB, ubB] = applySet(base, base.lb, base.ub, sets{i});
    wb = lpGrowth(Pb, lbB, ubB); db = lpGrowth(Pb, lbB.*~mB, ubB.*~mB); x2b = lpGrowth(Pb, lbB.*~m2b, ubB.*~m2b);
    ob = sprintf('%d', wb >= 0.1*muB0 && db < 0.1*wb && x2b >= 0.1*wb);
  else, ob = '1'; end
  fprintf(fid, '%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%s', bg, keys{i}, numel(sets{i}), w/mu0, d/w, w/w, x2/w, wr/muR0, dr/max(wr,eps), ob);
  for c = [sets{i} repmat({''}, 1, 2-numel(sets{i}))]
    if isempty(c{1}), fprintf(fid, '\t\t\t\t\t'); continue; end
    r = strtok(c{1}, ':'); j = find(strcmp(an.rxns, r));
    fprintf(fid, '\t%s\t%s\t%s\t%s\t%s', c{1}, category(an, j), an.grRules{j}, an.rxnNames{j}, char(constructEquations(an, j)));
  end
  fprintf(fid, '\n');
end
fclose(fid);
% GPR route: reactions whose removal in the double knockout only (as if their GPR
% depended on GPD1 or GPD2) makes it lethal; wild type and singles unaffected.
[~, xd] = lpPFBA(Pa, an.lb.*~mA, an.ub.*~mA);
fid = fopen(fullfile(ws,'gpd',sprintf('gpr_route_%s.tsv',bg)),'w');
fprintf(fid, 'rxn\tdko_an\twt_without_an\tcategory\tgenes\tname\tequation\n'); n = 0; nd = 0;
for j = find(abs(xd) > 1e-7 & ~ismember(an.rxns, {'r_2111','r_4041'}))'
  lb = an.lb.*~mA; ub = an.ub.*~mA; lb(j) = 0; ub(j) = 0;
  d = lpGrowth(Pa, lb, ub);
  if d < 0.1*mu0
    lbw = an.lb; ubw = an.ub; lbw(j) = 0; ubw(j) = 0; ww = lpGrowth(Pa, lbw, ubw) / mu0; n = n + 1; nd = nd + (ww >= 0.1);
    fprintf(fid, '%s\t%.4f\t%.4f\t%s\t%s\t%s\t%s\n', an.rxns{j}, d/mu0, ww, category(an, j), an.grRules{j}, an.rxnNames{j}, char(constructEquations(an, j)));
  end
end
fclose(fid); fprintf('[%s] GPR route: %d reactions, %d of them dispensable for the wild type\n', bg, n, nd);
end

function z = koMask(m, g)
mk = removeGenes(m, g); z = mk.lb == 0 & mk.ub == 0 & ~(m.lb == 0 & m.ub == 0);
end

function [lb, ub] = applySet(m, lb, ub, set)
for c = set
  [r, t] = strtok(c{1}, ':'); t = t(2:end); j = strcmp(m.rxns, r);
  switch t
    case 'block', lb(j) = 0; ub(j) = 0;
    case 'noFwd', ub(j) = 0;
    case 'noRev', lb(j) = 0;
  end
end
end

function c = category(m, j)
nm = lower(m.rxnNames{j}); mets = find(m.S(:,j));
names = m.metNames(mets); generic = any(contains(lower(names), {'backbone','chain'}));
if contains(nm, 'exchange') || numel(mets) == 1, c = 'exchange';
elseif contains(nm, {'pseudoreaction','slime','maintenance'}) || generic, c = 'lipid/pseudo formalism';
else
  sub = unique(names(m.S(mets,j) < 0)); prd = unique(names(m.S(mets,j) > 0));
  core = @(x) setdiff(x, {'H+'});
  if ~isempty(intersect(core(sub), core(prd))) && numel(unique(m.metComps(mets))) > 1, c = 'transport';
  else, c = 'enzyme'; end
end
if isempty(m.grRules{j}), c = [c ', no gene']; end
end

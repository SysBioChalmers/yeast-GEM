function validate(tag, mods, fn)
% Repository growth/essentiality tests plus deletion checks for one curation set.
% fn (optional): function handle model -> model, applied after mods (for changes that
% applyMods cannot express, such as gene rules and new reactions).
ws = initGpd(); yg = fullfile(ws,'ygem912');
f = fullfile(ws,'gpd','m912aer.mat');
if isfile(f), s = load(f); m0 = s.model; else, m0 = loadYeastYaml(fullfile(yg,'model','yeast-GEM.yml')); model = m0; save(f,'model'); end
m = applyMods(m0, mods);
if nargin > 2, m = fn(m); end
R.tag = tag; R.mods = mods;
here = pwd; cd(fullfile(yg,'code','modelTests'));
set(0,'DefaultFigureVisible','off');
R.growthR2 = growth(m);
[R.essAcc, tp, tn, fn, fp] = essentialGenes(m);
R.essCounts = [numel(tp) numel(tn) numel(fn) numel(fp)];
an = applyEnvironment(m,'anaerobic');
flux = anaerobic_flux_predictions(an); R.fluxMFE = flux.medianFoldError; R.fluxUnpred = flux.unpredicted;
met = plotAnaerobic(an,false); R.exchMRE = met.meanRelativeError; R.nh4PerATPase = met.ammoniumPerATPase;
cd(here);
fprintf('[%s] growth R2 %.4f | essentiality acc %.4f (TP %d TN %d FN %d FP %d) | anaerobic flux MFE %.4f (unpredicted %d) | exchange MRE %.4f | NH4/ATPase %.3f\n', ...
  tag, R.growthR2, R.essAcc, R.essCounts, R.fluxMFE, R.fluxUnpred, R.exchMRE, R.nh4PerATPase);

% gpd / gpp strains, aerobic and anaerobic, plus acetoin / acetaldehyde rescue
aer = setParam(m,'lb','r_1714',-10);
anb = setParam(an,'lb','r_1714',-20);
strains = {'wt',{}; 'gpd1',{'YDL022W'}; 'gpd2',{'YOL059W'}; 'gpd1 gpd2',{'YDL022W','YOL059W'}; 'gpp1 gpp2',{'YIL053W','YER062C'}; 'frd1 osm1',{'YEL047C','YJR051W'}; 'adh3 gpd2',{'YMR083W','YOL059W'}};
acx = find(strcmpi(an.rxnNames,'(R)-acetoin exchange') | strcmpi(an.rxnNames,'acetoin exchange'));
aldx = find(strcmpi(an.rxnNames,'acetaldehyde exchange'));
R.strains = strains(:,1);
for k = 1:size(strains,1)
  R.aer(k) = koGrowth(aer, strains{k,2});
  R.an(k)  = koGrowth(anb, strains{k,2});
  a2 = anb; a2.lb(acx) = -5; R.anAcetoin(k) = koGrowth(a2, strains{k,2});
  a3 = anb; a3.lb(aldx) = -5; R.anAcetald(k) = koGrowth(a3, strains{k,2});
  fprintf('[%s] %-10s aerobic %.4f | anaerobic %.4f | +acetoin %.4f | +acetaldehyde %.4f\n', tag, strains{k,1}, R.aer(k), R.an(k), R.anAcetoin(k), R.anAcetald(k));
end
fprintf('[%s] acetoin exchange %s, acetaldehyde exchange %s\n', tag, strjoin(an.rxns(acx),','), strjoin(an.rxns(aldx),','));
% wild-type anaerobic byproducts (pFBA, glucose 20)
[~, sw] = koGrowth(anb, {}, true);
show = {'r_1808','r_1761','r_2056','r_1634','r_4659','r_1810','r_2033','r_1654'};
[~,ii] = ismember(show, anb.rxns);
fprintf('[%s] wt anaerobic pFBA: %s\n', tag, strjoin(arrayfun(@(k) sprintf('%s %s %.3f', show{k}, anb.rxnNames{ii(k)}, sw.x(ii(k))), 1:numel(show), 'uni', 0), '; '));

% single-gene deletion screens
rich = completeY7(m);
conds = {'aer_minimal', aer; 'an_minimal', anb; 'aer_complete', setParam(rich,'lb','r_1714',-20); 'an_complete', setParam(applyEnvironment(rich,'anaerobic'),'lb','r_1714',-20)};
for c = 1:4
  mc = conds{c,2};
  [genes, ~, ~, ~, ratio] = findGeneDeletions(mc, 'sgd');
  r = ones(numel(mc.genes),1); r(genes) = ratio;
  R.ko.(conds{c,1}) = r; R.koGenes = mc.genes;
  fprintf('[%s] %s: %d lethal genes (ratio < 1e-6), %d with ratio < 0.5\n', tag, conds{c,1}, nnz(r < 1e-6), nnz(r < 0.5));
end
save(fullfile(ws,'gpd',['validate_' tag '.mat']), 'R');
end

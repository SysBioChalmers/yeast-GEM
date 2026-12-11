function supportedSet()
% Combine every change the literature check supports and test the gpd benchmark:
% anaerobic (glucose 20) wild type, gpd1, gpd2, gpd1 gpd2, gpp1 gpp2; aerobic (glucose 10)
% wild type and gpd1 gpd2; anaerobic gpd1 gpd2 rescue by acetaldehyde, acetoin,
% acetate alone and mhpF plus acetate.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model;

aaNames = {'L-alanine','L-arginine','L-asparagine','L-aspartate','L-cysteine','L-glutamate','L-glutamine', ...
  'glycine','L-glycine','L-histidine','L-isoleucine','L-leucine','L-lysine','L-methionine','L-phenylalanine', ...
  'L-proline','L-serine','L-threonine','L-tryptophan','L-tyrosine','L-valine','ornithine','L-ornithine', ...
  'L-citrulline','4-aminobutanoate','2-aminobutanoate'};
phNames = {'6-phospho-D-gluconate','D-mannose 1-phosphate','2-phospho-D-glyceric acid', ...
  '3-phosphonato-D-glycerate(3-)','3-phospho-serine','GMP','AMP','CMP','N(omega)-phospho-L-arginine'};
% amino acids with excretion evidence in issue #434 (13 moderate, 5 weak)
excreted = {'L-alanine','L-asparagine','L-glutamate','L-glutamine','L-isoleucine','L-leucine','L-phenylalanine', ...
  'L-proline','L-serine','L-threonine','L-tryptophan','L-tyrosine','L-valine','L-arginine','L-aspartate', ...
  'L-histidine','L-lysine','L-methionine'};

[aaMods, aaTab] = symMods(m0, aaNames); [phMods, phTab] = symMods(m0, phNames);
fprintf('Amino-acid/H+ symporters made import-only (%d):\n', numel(aaMods)); fprintf('  %s\n', aaTab{:});
fprintf('Phosphoester/H+ symporters made import-only (%d):\n', numel(phMods)); fprintf('  %s\n', phTab{:});
glyName = aaNames{find(ismember(aaNames, m0.metNames(strcmp(m0.comps(m0.metComps),'e'))) & contains(aaNames,'glycine'), 1)};

T = classMods('T');
X = {'r_0119','r_0334','r_1997','r_1700:rev','r_4784:fwd','r_4608','r_4681:fwd','r_4686:rev','r_4570:rev'};
S = [T aaMods phMods X];
V = {'9.1.2', {}, {};
     'T', T, {};
     'T + amino-acid symporters', [T aaMods], {};
     'S: all supported, no exporters', S, {};
     'S + exporters (#434 amino acids)', S, excreted;
     'S + exporters + glycine exporter', S, [excreted {glyName}];
     'S + exporters + Cha1 off (expression, not structural)', [S {'r_0692'}], excreted};

d = {'YDL022W','YOL059W'}; gp = {'YIL053W','YER062C'};
muRef = NaN;
fprintf('\n%-52s %7s %6s %6s %6s %7s %7s | %7s %7s | %6s %6s %6s %6s | %6s %6s %6s\n', 'set', 'wt_an', 'wt/ref', 'gpd1', 'gpd2', 'gpd12', 'gpp12', ...
  'wt_aer', 'gpd12a', '+acald', '+acoin', '+acet', '+mhpF', 'Hom6', 'prop', 'gly');
for k = 1:size(V,1)
  m = applyMods(m0, V{k,2});
  m = addExporters(m, V{k,3});
  aer = setParam(m,'lb','r_1714',-10);
  an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
  muW = koGrowth(an, {}); if k == 1, muRef = muW; end
  mu1 = koGrowth(an, d(1)); mu2 = koGrowth(an, d(2));
  [muD, sol] = koGrowth(an, d, true); muP = koGrowth(an, gp);
  muWa = koGrowth(aer, {}); muDa = koGrowth(aer, d);
  r = rescues(an, d);
  if muD > 1e-6, f = @(id) sol.x(strcmp(an.rxns, id)); fl = [f('r_0546') f('r_4659') f('r_1810')]; else, fl = nan(1,3); end
  fprintf('%-52s %7.4f %6.2f %6.2f %6.2f %7.3f %7.3f | %7.4f %7.3f | %6.3f %6.3f %6.3f %6.3f | %6.2f %6.2f %6.2f\n', V{k,1}, muW, muW/muRef, ...
    mu1/muW, mu2/muW, muD/muW, muP/muW, muWa, muDa/max(muWa,eps), r/muW, fl);
  if k == 5, save(fullfile(ws,'gpd','supportedSet.mat'), 'S', 'excreted', 'aaMods', 'phMods'); end
end
fprintf('Ratios: mutants and rescues relative to the same set''s anaerobic wild type; wt/ref relative to 9.1.2.\n');
fprintf('Fluxes of the anaerobic gpd1 gpd2 (pFBA, mmol/gDW/h): Hom6-NADH r_0546, propanol r_4659, glycine r_1810.\n');
end

function [mods, tab] = symMods(m, names)
% Reversible X/H+ symporters (X[e] + H+[e] <=> X[c] + H+[c]) for X in names: forbid export.
comp = m.comps(m.metComps); mods = {}; tab = {};
hE = find(strcmp(m.metNames,'H+') & strcmp(comp,'e')); hC = find(strcmp(m.metNames,'H+') & strcmp(comp,'c'));
for j = find(m.S(hE,:) ~= 0 & m.S(hC,:) ~= 0)
  o = setdiff(find(m.S(:,j)), [hE hC]);
  if numel(o) ~= 2 || ~strcmp(m.metNames{o(1)}, m.metNames{o(2)}) || ~ismember(m.metNames{o(1)}, names), continue; end
  xe = o(strcmp(comp(o),'e')); if numel(xe) ~= 1, continue; end
  if sign(m.S(xe,j)) ~= sign(m.S(hE,j)), continue; end          % antiport, not symport
  if ~(m.lb(j) < 0 && m.ub(j) > 0), continue; end               % already one-directional
  if m.S(xe,j) < 0, mods{end+1} = [m.rxns{j} ':fwd']; else, mods{end+1} = [m.rxns{j} ':rev']; end %#ok<AGROW>
  tab{end+1} = sprintf('%s %s (%s)', m.rxns{j}, m.metNames{xe}, m.grRules{j}); %#ok<AGROW>
end
end

function m = addExporters(m, names)
% Gene-less H+ antiport exporters X[c] + H+[e] -> X[e] + H+[c] (Aqr1/Qdr2/Qdr3 type).
if isempty(names), return; end
r.rxns = strcat('test_exp_', regexprep(names, '[^A-Za-z0-9]', '_'));
r.equations = cellfun(@(n) sprintf('%s[c] + H+[e] => %s[e] + H+[c]', n, n), names, 'uni', 0);
r.rxnNames = cellfun(@(n) sprintf('%s export, H+ antiport (test)', n), names, 'uni', 0);
r.lb = zeros(numel(names),1); r.ub = 1000*ones(numel(names),1);
m = addRxns(m, r, 3, [], false);
end

function r = rescues(an, d)
% Anaerobic gpd1 gpd2 with acetaldehyde, acetoin, acetate alone, and mhpF plus acetate.
a = an; a.lb(strcmp(a.rxns,'r_1631')) = -5; r(1) = koGrowth(a, d);
b = addTransport(an, 'c', {'e'}, {'(R)-acetoin'}, true, false, 'test_');
ie = find(strcmp(b.metNames,'(R)-acetoin') & strcmp(b.comps(b.metComps),'e'));
b = addExchangeRxns(b, 'both', ie); b.lb(end) = -5; r(2) = koGrowth(b, d);
c = an; c.lb(strcmp(c.rxns,'r_1634')) = -1000; r(3) = koGrowth(c, d);
x.rxns = {'test_mhpF'}; x.equations = {'acetyl-CoA[c] + NADH[c] + H+[c] <=> acetaldehyde[c] + coenzyme A[c] + NAD[c]'};
x.rxnNames = {'acetylating acetaldehyde dehydrogenase (E. coli mhpF, test)'}; x.lb = -1000; x.ub = 1000;
c = addRxns(c, x, 3, [], false); r(4) = koGrowth(c, d);
end

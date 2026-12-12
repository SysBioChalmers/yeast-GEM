function unscreened(bgs, vars)
% Corrections that the pair screens did not cover, tested on 9.1.2, T and the supported set S
% (supportedSet.mat must exist). For every background and variant: anaerobic (glucose 20) wild
% type, gpd1 gpd2 and gpp1 gpp2; aerobic (glucose 10) wild type and gpd1 gpd2; the four gpd1 gpd2
% rescues of supportedSet; the double knockout's main NADH sinks; and every strain of the gene
% list whose growth ratio moves by more than 0.01 against the same background without the variant.
if nargin < 1 || isempty(bgs), bgs = {'9.1.2','T','S'}; end
if nargin < 2 || isempty(vars), vars = variantNames(); end
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model;
t = load(fullfile(ws,'gpd','supportedSet.mat'));
B = struct('name', {'9.1.2','T','S'}, 'mods', {{}, classMods('T'), t.S});
B = B(ismember({B.name}, bgs));
d = {'YDL022W','YOL059W'}; gp = {'YIL053W','YER062C'};
G = {'dld1','YDL174C'; 'dld2','YDL178W'; 'dld3','YEL071W'; 'ser3 ser33',{'YER081W','YIL074C'}; 'jen1','YKL217W';
  'frd1','YEL047C'; 'osm1','YJR051W'; 'frd1 osm1',{'YEL047C','YJR051W'}; 'acs1','YAL054C'; 'acs2','YLR153C';
  'faa1','YOR317W'; 'faa2','YER015W'; 'faa3','YIL009W'; 'faa4','YMR246W'; 'ypr011c','YPR011C';
  'ppt2','YPL148C'; 'pcd1','YLR151C'; 'cab4','YGR277C'; 'cab5','YDR196C'; 'leu5','YHR002W'};
fprintf('%-6s %-9s %7s %6s %6s %6s | %7s %6s | %6s %6s %6s %6s | %6s %6s %6s %6s | %6s %6s %6s %6s\n', 'bg', 'variant', ...
  'wt_an', 'wt/bg', 'gpd12', 'gpp12', 'wt_aer', 'gpd12a', '+acald', '+acoin', '+acet', '+mhpF', ...
  'Hom6', 'prop', 'Dlac', 'gly', 'wtGlyc', 'wtEtOH', 'wtDlac', 'newRx');
for b = B
  ref = [];
  for v = [{'none'} vars]
    m = unscreenedVariant(applyMods(m0, b.mods), v{1});
    aer = setParam(m,'lb','r_1714',-10);
    an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
    [muW, sw] = koGrowth(an, {}, true);
    if isempty(ref), ref.mu = muW; end
    [muD, sol] = koGrowth(an, d, true); muP = koGrowth(an, gp);
    muWa = koGrowth(aer, {}); muDa = koGrowth(aer, d);
    r = gpdRescues(an, d);
    f = @(x, id) x(strcmp(an.rxns, id));
    if muD > 1e-6, fl = [f(sol.x,'r_0546') f(sol.x,'r_4659') f(sol.x,'r_1546') f(sol.x,'r_1810')]; else, fl = nan(1,4); end
    nr = find(startsWith(an.rxns, 'test_v_'), 1);
    if isempty(nr), mx = NaN; else, a2 = an; a2.c(:) = 0; a2.c(nr) = 1; a2.lb(strcmp(a2.rxns,'r_2111')) = 0.99*muW; q = solveLP(a2); if isempty(q.x), mx = 0; else, mx = q.x(nr); end, end
    fprintf('%-6s %-9s %7.4f %6.3f %6.3f %6.3f | %7.4f %6.3f | %6.3f %6.3f %6.3f %6.3f | %6.2f %6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f %6.2f\n', ...
      b.name, v{1}, muW, muW/ref.mu, muD/muW, muP/muW, muWa, muDa/max(muWa,eps), r/muW, fl, ...
      f(sw.x,'r_1808'), f(sw.x,'r_1761'), f(sw.x,'r_1546'), mx);
    % strains of the gene list, as fractions of the same model's wild type
    gr = zeros(size(G,1), 2);
    for k = 1:size(G,1)
      g = cellstr(G{k,2}); g = g(ismember(g, m.genes));
      if isempty(g), gr(k,:) = NaN; continue; end
      gr(k,:) = [koGrowth(an, g)/muW, koGrowth(aer, g)/muWa];
    end
    if strcmp(v{1}, 'none'), ref.gr = gr; continue; end
    ch = find(any(abs(gr - ref.gr) > 0.01, 2) | xor(isnan(gr(:,1)), isnan(ref.gr(:,1))));
    for k = ch', fprintf('        %-9s strain %-11s anaerobic %6.3f -> %6.3f, aerobic %6.3f -> %6.3f\n', v{1}, G{k,1}, ref.gr(k,1), gr(k,1), ref.gr(k,2), gr(k,2)); end
  end
end
fprintf('wt/bg: anaerobic wild type relative to the background without a variant. Mutants and rescues relative to the same model''s wild type.\n');
fprintf('Fluxes (pFBA, mmol/gDW/h): Hom6-NADH r_0546, propanol r_4659, D-lactate r_1546, glycine r_1810 in the anaerobic gpd1 gpd2; glycerol r_1808, ethanol r_1761 and D-lactate r_1546 in the anaerobic wild type.\n');
fprintf('newRx: largest flux of the variant''s new reaction with the anaerobic wild type at 99%% of its growth.\n');
end

function n = variantNames()
n = {'dld3c','dld3cJ','frd1','frdClass','faaAcs1','faaNone','papNone','pcd1','pcd1t','acp','acpSrc'};
end

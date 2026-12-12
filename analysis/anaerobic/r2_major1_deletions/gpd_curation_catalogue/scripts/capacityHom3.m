function capacityHom3(bgs)
% Benchmark with an upper bound on aspartate kinase (r_0215, Hom3) at the capacities estimated
% in research_notes/.../H_hom6_threonine_capacity.md: 1.06 (highest reported abundance), 0.27
% (median abundance x kcat), 0.21 (median abundance x specific activity), 0.14 (0.27 with
% threonine feedback at the measured pool). This is a flux bound, a test of the capacity
% explanation and not a structural curation. Rich medium is completeY7 (as in validate).
if nargin < 1, bgs = {'9.1.2','T','S'}; end
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m0 = s.model;
t = load(fullfile(ws,'gpd','supportedSet.mat'));
B = struct('name', {'9.1.2','T','S'}, 'mods', {{}, classMods('T'), t.S}); B = B(ismember({B.name}, bgs));
d = {'YDL022W','YOL059W'}; gp = {'YIL053W','YER062C'};
caps = [Inf 1.06 0.27 0.21 0.14];
fprintf('%-6s %6s | %7s %6s %6s %6s | %7s %6s | %6s %6s %6s %6s | %7s %6s | %6s %6s %6s %6s\n', 'bg', 'r_0215', ...
  'wt_an', 'wt/bg', 'gpd12', 'gpp12', 'wt_aer', 'gpd12a', '+acald', '+acoin', '+acet', '+mhpF', 'wt_rich', 'gpd12r', ...
  'wtAK', 'dkoAK', 'prop', 'glyR');
for b = B
  mb = applyMods(m0, b.mods); ref = NaN;
  for c = caps
    m = mb; m.ub(strcmp(m.rxns,'r_0215')) = c;
    aer = setParam(m,'lb','r_1714',-10);
    an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
    rich = setParam(applyEnvironment(completeY7(m),'anaerobic'),'lb','r_1714',-20);
    [muW, sw] = koGrowth(an, {}, true); [muWr, swr] = koGrowth(rich, {}, true); if isnan(ref), ref = muW; end
    [muD, sd] = koGrowth(an, d, true); muP = koGrowth(an, gp);
    muWa = koGrowth(aer, {}); muDa = koGrowth(aer, d);
    muDr = koGrowth(rich, d);
    r = gpdRescues(an, d);
    f = @(x, id) x(strcmp(an.rxns, id));
    if muD > 1e-6, ak = f(sd.x,'r_0215'); pr = f(sd.x,'r_4659'); else, ak = NaN; pr = NaN; end
    fprintf('%-6s %6.2f | %7.4f %6.3f %6.3f %6.3f | %7.4f %6.3f | %6.3f %6.3f %6.3f %6.3f | %7.4f %6.3f | %6.3f %6.3f %6.2f %6.3f\n', ...
      b.name, c, muW, muW/ref, muD/max(muW,eps), muP/max(muW,eps), muWa, muDa/max(muWa,eps), r/max(muW,eps), ...
      muWr, muDr/max(muWr,eps), f(sw.x,'r_0215'), ak, pr, swr.x(strcmp(rich.rxns,'r_1808')));
  end
end
fprintf('wt/bg: anaerobic wild type relative to the same background without a bound. Mutants and rescues relative to the same model''s wild type.\n');
fprintf('wt_rich, gpd12r: anaerobic, completeY7 medium. wtAK, dkoAK: r_0215 flux (pFBA) in the anaerobic wild type and gpd1 gpd2; prop: propanol r_4659 in the gpd1 gpd2; glyR: glycerol exchange r_1808 of the wild type in completeY7.\n');
end

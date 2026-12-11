function strainPanel(tag, mods)
% Deletion strains with anaerobic data (knockoutPanel.m list) plus gpd/gpp combinations:
% aerobic (glucose 10) and anaerobic (glucose 20) growth, anaerobic glycerol and propanol,
% and anaerobic rescue of gpd1 gpd2 by acetaldehyde or acetoin (added exchange + diffusion, test copy only).
ws = initGpd();
s = load(fullfile(ws,'gpd','m912aer.mat')); m = applyMods(s.model, mods);
aer = setParam(m,'lb','r_1714',-10);
an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
anA = addTransport(an, 'c', {'e'}, {'(R)-acetoin'}, true, false, 'test_');
ie = find(strcmp(anA.metNames,'(R)-acetoin') & strcmp(anA.comps(anA.metComps),'e'));
anA = addExchangeRxns(anA, 'both', ie);
anA.lb(end) = 0;   % secretion only by default
strains = {'wild type',{}; 'adh3',{'YMR083W'}; 'mae1',{'YKL029C'}; 'ald6',{'YPL061W'}; 'ald5',{'YER073W'}; 'ald4',{'YOR374W'};
  'ald6 ald4 ald5',{'YPL061W','YOR374W','YER073W'}; 'kgd1',{'YIL125W'}; 'gdh1',{'YOR375C'}; 'gdh1 gdh3',{'YOR375C','YAL062W'};
  'sdh1',{'YKL148C'}; 'gpd1',{'YDL022W'}; 'gpd2',{'YOL059W'}; 'gpd1 gpd2',{'YDL022W','YOL059W'}; 'gpp1',{'YIL053W'};
  'gpp2',{'YER062C'}; 'gpp1 gpp2',{'YIL053W','YER062C'}; 'frd1',{'YEL047C'}; 'osm1',{'YJR051W'}; 'frd1 osm1',{'YEL047C','YJR051W'};
  'ole1',{'YGL055W'}; 'adh3 gpd2',{'YMR083W','YOL059W'}; 'hom6',{'YJR139C'}; 'gly1',{'YEL046C'}; 'cha1',{'YCL064C'}; 'lot6',{'YLR011W'}};
fprintf('[%s] %-15s %8s %8s %8s %8s %8s %8s\n', tag, 'strain', 'aer_mu', 'an_mu', 'an_Ygly', 'an_prop', 'an_succ', 'an_secr');
for k = 1:size(strains,1)
  g = strains{k,2}(ismember(strains{k,2}, m.genes));
  muA = koGrowth(aer, g);
  [muN, sol] = koGrowth(an, g, true);
  if muN > 1e-6, x = sol.x; yg = x(strcmp(an.rxns,'r_1808'))*92.09/(20*180.16); pr = x(strcmp(an.rxns,'r_4659')); su = x(strcmp(an.rxns,'r_2056'));
  else, yg = NaN; pr = NaN; su = NaN; end
  muAc = koGrowth(anA, g);  % acetoin secretion allowed
  fprintf('[%s] %-15s %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n', tag, strains{k,1}, muA, muN, yg, pr, su, muAc);
end
d = {'YDL022W','YOL059W'};
a2 = anA; a2.lb(end) = -5; r1 = koGrowth(a2, d);
a3 = an; a3.lb(strcmp(a3.rxns,'r_1631')) = -5; r2 = koGrowth(a3, d);
a4 = anA; a4.lb(end) = -1; r3 = koGrowth(a4, d);
fprintf('[%s] gpd1 gpd2 anaerobic rescue: +acetoin 5 -> %.4f, +acetoin 1 -> %.4f, +acetaldehyde 5 -> %.4f\n', tag, r1, r3, r2);
end

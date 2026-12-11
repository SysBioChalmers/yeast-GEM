function groupA()
% Aerobic and anaerobic gpd1 gpd2 for the group A pairs (on T), and where the
% anaerobic dko gets its lipid backbone and disposes of NADH in T.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat'));
sets = {{}, {'r_3529:rev','r_3582:rev'}, {'r_3529:rev','r_3583:rev'}, {'r_3530:fwd','r_3584:fwd'}, {'r_3535:rev','r_3582:rev'}, ...
        {'r_3529:rev','r_3530:fwd','r_3535:rev','r_3582:rev','r_3583:rev','r_3584:fwd'}};
g = {'YDL022W','YOL059W'};
fprintf('%-48s %9s %9s %9s %9s\n','set (on T)','aer wt','aer dko','an wt','an dko');
for k = 1:numel(sets)
  m = applyMods(s.model, [classMods('T') sets{k}]);
  aer = setParam(m,'lb','r_1714',-10); an = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
  fprintf('%-48s %9.4f %9.4f %9.4f %9.4f\n', strjoin([{'T'} sets{k}],' '), koGrowth(aer,{}), koGrowth(aer,g), koGrowth(an,{}), koGrowth(an,g));
end
% where does LPA come from in the T dko?
an = setParam(applyEnvironment(applyMods(s.model, classMods('T')),'anaerobic'),'lb','r_1714',-20);
mk = removeGenes(an, g); sol = solveLP(mk, 1);
fprintf('\nT anaerobic dko, pFBA: reactions using NADPH[erm]/[lp], DHAP[erm]/[lp], and NADH kinase / transhydrogenase-like steps\n');
mets = {'NADPH[erm]','NADPH[lp]','dihydroxyacetone phosphate[erm]','dihydroxyacetone phosphate[lp]','glycerol 3-phosphate[c]','glycerol[c]'};
full = strcat(mk.metNames, '[', mk.comps(mk.metComps), ']');
for q = 1:numel(mets)
  j = find(strcmp(full, mets{q})); if isempty(j), continue; end
  fprintf('%s:\n', mets{q});
  for i = find(mk.S(j,:) ~= 0 & abs(sol.x') > 1e-7)
    fprintf('   %+8.4f %-8s %-50s %s\n', full(mk.S(j,i))*sol.x(i), mk.rxns{i}, mk.rxnNames{i}, mk.grRules{i});
  end
end
i = find(strcmp(mk.rxns,'r_0771')); fprintf('NADH kinase r_0771 flux %.4f\n', sol.x(i));
end

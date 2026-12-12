function r = gpdRescues(an, d)
% Anaerobic gpd1 gpd2 growth with acetaldehyde, acetoin, acetate alone, and mhpF plus acetate (as supportedSet).
a = an; a.lb(strcmp(a.rxns,'r_1631')) = -5; r(1) = koGrowth(a, d);
b = addTransport(an, 'c', {'e'}, {'(R)-acetoin'}, true, false, 'test_');
ie = find(strcmp(b.metNames,'(R)-acetoin') & strcmp(b.comps(b.metComps),'e'));
b = addExchangeRxns(b, 'both', ie); b.lb(end) = -5; r(2) = koGrowth(b, d);
c = an; c.lb(strcmp(c.rxns,'r_1634')) = -1000; r(3) = koGrowth(c, d);
x.rxns = {'test_mhpF'}; x.equations = {'acetyl-CoA[c] + NADH[c] + H+[c] <=> acetaldehyde[c] + coenzyme A[c] + NAD[c]'};
x.rxnNames = {'acetylating acetaldehyde dehydrogenase (E. coli mhpF, test)'}; x.lb = -1000; x.ub = 1000;
c = addRxns(c, x, 3, [], false); r(4) = koGrowth(c, d);
end

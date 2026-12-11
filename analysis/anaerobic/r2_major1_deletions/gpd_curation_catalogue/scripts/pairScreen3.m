function pairScreen3(bg, nw, w)
% Complete screen of single and paired structural changes (block a reaction or
% forbid one direction) on background bg ('base' = 9.1.2, 'T' = 9.1.2 plus classMods('T')),
% anaerobic, glucose 20. Records every change set that makes gpd1 gpd2 lethal (< 10% of
% its own wild type) while that wild type keeps >= 10% of the background wild type.
% Worker w of nw. Exact pruning: a change can only lower growth if it touches a
% reaction that carries flux in the current optimum, so only support reactions are tried.
ws = initGpd();
if strcmp(bg,'T'), bm = classMods('T'); else, bm = {}; end
model = applyMods(prepModel(20), bm); P = lpSetup(model); lb0 = model.lb; ub0 = model.ub;
gpd  = ismember(model.rxns, {'r_0491','r_0492'});
mk = removeGenes(model, {'YDL022W'}); g1 = mk.lb == 0 & mk.ub == 0 & ~(lb0 == 0 & ub0 == 0);
mk = removeGenes(model, {'YOL059W'}); g2 = mk.lb == 0 & mk.ub == 0 & ~(lb0 == 0 & ub0 == 0);
nm = lower(model.rxnNames);
gen = any(model.S(contains(lower(model.metNames), {'backbone','chain'}), :), 1)';
skip = ismember(model.rxns, {'r_2111','r_4041','r_0491','r_0492'});
prm.OutputFlag = 0; prm.FeasibilityTol = 1e-9; prm.OptimalityTol = 1e-9; prm.Threads = 1; prm.Method = 1;
[mu0, bW] = solveW(P, lb0, ub0, prm, []);
[~, bD] = solveW(P, lb0.*~gpd, ub0.*~gpd, prm, []);
[muD0, xd] = lpPFBA(P, lb0.*~gpd, ub0.*~gpd);
ch1 = changesFor(xd, lb0, ub0, skip);
if w == 1, fprintf('wt %.4f dko %.4f (%.2f); %d support changes, %d reactions skipped (growth, biomass, GPD)\n', mu0, muD0, muD0/mu0, size(ch1,1), nnz(skip)); end
fid = fopen(fullfile(ws,'gpd','pairs3',bg,sprintf('w%d.tsv',w)),'w');
fprintf(fid,'rxn1\tchange1\trxn2\tchange2\twt\tdko\tgpd1\tgpd2\n');
t = tic; nLP = 0; mine = w:nw:size(ch1,1);
for a = mine
  [lb1, ub1] = applyChange(lb0, ub0, ch1(a,:));
  [muW1, bW1] = solveW(P, lb1, ub1, prm, bW); nLP = nLP+1;
  if muW1 < 0.1*mu0, continue; end
  [muD1, bD1] = solveW(P, lb1.*~gpd, ub1.*~gpd, prm, bD); nLP = nLP+1;
  if muD1 < 0.1*muW1
    rec(fid, model, ch1(a,:), {0,''}, muW1, muD1, solveW(P, lb1.*~g1, ub1.*~g1, prm, bW1), solveW(P, lb1.*~g2, ub1.*~g2, prm, bW1)); continue;
  end
  [~, xd1] = lpPFBA(P, lb1.*~gpd, ub1.*~gpd); nLP = nLP+2;
  ch2 = changesFor(xd1, lb1, ub1, skip);
  for b = 1:size(ch2,1)
    [lb2, ub2] = applyChange(lb1, ub1, ch2(b,:));
    muD = solveW(P, lb2.*~gpd, ub2.*~gpd, prm, bD1); nLP = nLP+1;
    if muD >= 0.1*mu0, continue; end
    [muW, bW2] = solveW(P, lb2, ub2, prm, bW1); nLP = nLP+1;
    if muW < 0.1*mu0 || muD >= 0.1*muW, continue; end
    rec(fid, model, ch1(a,:), ch2(b,:), muW, muD, solveW(P, lb2.*~g1, ub2.*~g1, prm, bW2), solveW(P, lb2.*~g2, ub2.*~g2, prm, bW2)); nLP = nLP+2;
  end
  k = find(mine == a);
  if mod(k,10) == 0, fprintf('w%d: %d/%d first changes, %d LPs, %.0f s\n', w, k, numel(mine), nLP, toc(t)); end
end
fclose(fid);
fprintf('w%d done: %d LPs in %.0f s\n', w, nLP, toc(t));
end

function [mu, basis] = solveW(P, lb, ub, prm, basis0)
P.lb = lb; P.ub = ub;
if ~isempty(basis0), P.vbasis = basis0.v; P.cbasis = basis0.c; end
r = gurobi(P, prm);
if strcmp(r.status,'OPTIMAL'), mu = r.objval; basis.v = r.vbasis; basis.c = r.cbasis; else, mu = 0; basis = basis0; end
end

function rec(fid, model, c1, c2, muW, muD, mu1, mu2)
r2 = ''; if c2{1} > 0, r2 = model.rxns{c2{1}}; end
fprintf(fid, '%s\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\n', model.rxns{c1{1}}, c1{2}, r2, c2{2}, muW, muD, mu1, mu2);
end

function ch = changesFor(x, lb, ub, skip)
tol = 1e-7; ch = {};
for i = find(abs(x) > tol & ~skip)'
  if x(i) > tol && lb(i) < 0, ch(end+1,:) = {i,'noFwd'}; %#ok<AGROW>
  elseif x(i) < -tol && ub(i) > 0, ch(end+1,:) = {i,'noRev'}; %#ok<AGROW>
  else, ch(end+1,:) = {i,'block'}; end %#ok<AGROW>
end
end

function [lb, ub] = applyChange(lb, ub, c)
i = c{1};
switch c{2}
  case 'block', lb(i) = 0; ub(i) = 0;
  case 'noFwd', ub(i) = 0;
  case 'noRev', lb(i) = 0;
end
end

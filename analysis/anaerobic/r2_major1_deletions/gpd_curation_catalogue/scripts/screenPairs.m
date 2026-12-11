function screenPairs()
% All pairs of single changes (block / forbid the used direction) that make the
% dko lethal (< 5% wt) while wt and gpd2 stay >= 50% of the base wt.
initGpd(); ws = initGpdWs();
model = prepModel(19.1); P = lpSetup(model); lb0 = model.lb; ub0 = model.ub;
gpd = ismember(model.rxns, {'r_0491','r_0492'}); g2 = strcmp(model.rxns,'r_0492');
muBase = lpGrowth(P, lb0, ub0);
[~, xd] = lpPFBA(P, lb0.*~gpd, ub0.*~gpd);
skip = ismember(model.rxns, {'r_2111','r_4041'});
ch1 = changesFor(xd, lb0, ub0, skip);
fid = fopen(fullfile(ws,'gpd','pairs.tsv'),'w');
fprintf(fid,'rxn1\tchange1\trxn2\tchange2\twt\tgpd2\tdko\n');
seen = containers.Map(); t = tic; nLP = 0;
for a = 1:size(ch1,1)
  [lb1, ub1] = applyChange(lb0, ub0, ch1(a,:));
  muW1 = lpGrowth(P, lb1, ub1); nLP = nLP+1;
  if muW1 < 0.5*muBase, continue; end            % first change alone kills wt
  [muD1, xd1] = lpPFBA(P, lb1.*~gpd, ub1.*~gpd); nLP = nLP+1;
  if muD1 < 0.05*muBase, continue; end           % single hit, reported elsewhere
  ch2 = changesFor(xd1, lb1, ub1, skip);
  for b = 1:size(ch2,1)
    key = sort({sprintf('%d%s',ch1{a,1},ch1{a,2}), sprintf('%d%s',ch2{b,1},ch2{b,2})});
    key = strjoin(key,'|');
    if isKey(seen,key), continue; end
    seen(key) = true;
    [lb2, ub2] = applyChange(lb1, ub1, ch2(b,:));
    muD = lpGrowth(P, lb2.*~gpd, ub2.*~gpd); nLP = nLP+1;
    if muD >= 0.05*muBase, continue; end
    muW = lpGrowth(P, lb2, ub2); muG2 = lpGrowth(P, lb2.*~g2, ub2.*~g2); nLP = nLP+2;
    if muW >= 0.5*muBase && muG2 >= 0.5*muBase
      fprintf(fid,'%s\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\n', model.rxns{ch1{a,1}}, ch1{a,2}, model.rxns{ch2{b,1}}, ch2{b,2}, muW, muG2, muD);
    end
  end
  if mod(a,20)==0, fprintf('%d/%d first changes, %d LPs, %.0f s\n', a, size(ch1,1), nLP, toc(t)); end
end
fclose(fid);
fprintf('done: %d LPs in %.0f s\n', nLP, toc(t));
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
  case 'noFwd', ub(i) = 0;     % only reverse allowed
  case 'noRev', lb(i) = 0;     % only forward allowed
end
end

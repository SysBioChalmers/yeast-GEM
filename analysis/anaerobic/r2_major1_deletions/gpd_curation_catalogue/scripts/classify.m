function classify()
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m = s.model;
ec = repmat({''}, numel(m.rxns), 1); if isfield(m,'eccodes'), ec = m.eccodes; end
nm = lower(m.metNames);
has = @(i, names, sgn) any(ismember(nm(m.S(:,i)*sgn > 0), names));
nadOx = {'nad','nadp(+)'}; nadRed = {'nadh','nadph'};
fprintf('== EC 1.2.1.* and aldehyde dehydrogenases\n');
idx = find(startsWith(ec,'1.2.1.') | contains(ec,';1.2.1.') | contains(lower(m.rxnNames),'aldehyde dehydrogenase'));
for i = idx'
  mets = nm(m.S(:,i) ~= 0);
  tags = {};
  if any(strcmp(mets,'h2o')), tags{end+1} = 'H2O'; end
  if any(strcmp(mets,'phosphate')), tags{end+1} = 'Pi'; end
  if any(strcmp(mets,'coenzyme a')), tags{end+1} = 'CoA'; end
  if any(strcmp(mets,'atp')), tags{end+1} = 'ATP'; end
  if ~any(ismember(mets, [nadOx nadRed])), tags{end+1} = 'noNAD'; end
  oxFwd = has(i, nadOx, -1);   % NAD(P)+ consumed in the forward direction
  fprintf('%-8s %-12s [%5g %5g] oxFwd=%d %-14s %-50s %s | %s\n', m.rxns{i}, ec{i}, m.lb(i), m.ub(i), oxFwd, strjoin(tags,','), m.rxnNames{i}, char(constructEquations(m,i)), m.grRules{i});
end
fprintf('== EC 6.2.1.* and reactions with ATP -> AMP + diphosphate\n');
atp = find(strcmp(nm,'atp')); amp = find(strcmp(nm,'amp')); ppi = find(strcmp(nm,'diphosphate'));
for i = 1:numel(m.rxns)
  a = m.S(atp,i); b = m.S(amp,i); c = m.S(ppi,i);
  isAMP = (any(a < 0) && any(b > 0) && any(c > 0)) || (any(a > 0) && any(b < 0) && any(c < 0));
  if ~(isAMP || startsWith(ec{i},'6.2.1.')), continue; end
  if m.lb(i) < 0 && m.ub(i) > 0, rev = 'REV'; else, rev = 'irr'; end
  fprintf('%-8s %-12s %s [%5g %5g] %-50s %s | %s\n', m.rxns{i}, ec{i}, rev, m.lb(i), m.ub(i), m.rxnNames{i}, char(constructEquations(m,i)), m.grRules{i});
end
fprintf('== gene-less SEED-named reactions\n');
idx = find(startsWith(m.rxnNames,'seed:') & cellfun(@isempty, m.grRules));
for i = idx', fprintf('%-8s [%5g %5g] %-20s %s\n', m.rxns{i}, m.lb(i), m.ub(i), m.rxnNames{i}, char(constructEquations(m,i))); end
end

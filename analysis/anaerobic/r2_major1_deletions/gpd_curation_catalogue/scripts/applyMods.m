function model = applyMods(model, mods)
% mods: cell of strings 'r_xxxx' (block), 'r_xxxx:lb=v', 'r_xxxx:ub=v', 'r_xxxx:fwd' (lb 0), 'r_xxxx:rev' (ub 0)
for k = 1:numel(mods)
  t = strsplit(mods{k}, ':');
  i = find(strcmp(model.rxns, t{1}));
  assert(numel(i)==1, 'unknown reaction %s', t{1});
  if numel(t) == 1, model.lb(i) = 0; model.ub(i) = 0; continue; end
  for s = strsplit(t{2}, ',')
    s = s{1};
    if strcmp(s,'fwd'), model.lb(i) = 0;
    elseif strcmp(s,'rev'), model.ub(i) = 0;
    elseif startsWith(s,'lb='), model.lb(i) = str2double(s(4:end));
    elseif startsWith(s,'ub='), model.ub(i) = str2double(s(4:end));
    else, error('bad mod %s', mods{k}); end
  end
end
end

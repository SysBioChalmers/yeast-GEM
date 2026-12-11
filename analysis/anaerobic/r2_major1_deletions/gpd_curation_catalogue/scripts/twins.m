function twins()
% Reactions that occur as an NADH and an NADPH version with otherwise identical stoichiometry.
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat')); m = s.model;
nm = m.metNames; cp = m.comps(m.metComps);
map = containers.Map({'NADH','NADPH','NAD','NADP(+)'}, {'NAD(P)H','NAD(P)H','NAD(P)','NAD(P)'});
isH = strcmp(nm,'NADH') | strcmp(nm,'NAD'); isP = strcmp(nm,'NADPH') | strcmp(nm,'NADP(+)');
sig = repmat({''}, numel(m.rxns), 1); typ = zeros(numel(m.rxns),1); flip = ones(numel(m.rxns),1);
for i = 1:numel(m.rxns)
  j = find(m.S(:,i)); h = any(isH(j)); p = any(isP(j));
  if h == p, continue; end
  typ(i) = 1*h + 2*p;
  names = nm(j); for k = 1:numel(j), if isKey(map, names{k}), names{k} = map(names{k}); end, end
  keys = strcat(names, '[', cp(j), ']'); [keys, o] = sort(keys); v = full(m.S(j(o), i));
  if v(1) < 0, v = -v; flip(i) = -1; end
  sig{i} = strjoin(strcat(keys, '=', cellfun(@(x) sprintf('%g',x), num2cell(v), 'uni', 0))', ';');
end
idx = find(typ > 0); [u, ~, g] = unique(sig(idx));
fid = fopen(fullfile(ws,'gpd','twins.tsv'),'w');
fprintf(fid, 'pair\tnadh\tnadph\tsameGenes\tnadhBounds\tnadphBounds\tec\tname\tnadhGenes\tnadphGenes\tnadhNotes\tnadphNotes\tequationNADH\n');
n = 0; nsame = 0;
for k = 1:numel(u)
  r = idx(g == k); h = r(typ(r) == 1); p = r(typ(r) == 2);
  if isempty(h) || isempty(p), continue; end
  for a = h', for b = p'
    n = n + 1;
    ga = sort(strsplit(regexprep(m.grRules{a},'[()]|\s+and\s+|\s+or\s+',' '))); gb = sort(strsplit(regexprep(m.grRules{b},'[()]|\s+and\s+|\s+or\s+',' ')));
    ga = ga(~cellfun(@isempty,ga)); gb = gb(~cellfun(@isempty,gb));
    same = ~isempty(intersect(ga, gb)); nsame = nsame + same;
    bnd = @(i) sprintf('[%g %g]', m.lb(i), m.ub(i));
    note = @(i) '';
    if isfield(m,'rxnNotes'), note = @(i) strrep(char(m.rxnNotes{i}), sprintf('\t'), ' '); end
    ec = ''; if isfield(m,'eccodes'), ec = m.eccodes{a}; end
    fprintf(fid, '%d\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n', n, m.rxns{a}, m.rxns{b}, same, bnd(a), bnd(b), ec, m.rxnNames{a}, m.grRules{a}, m.grRules{b}, note(a), note(b), char(constructEquations(m,a)));
  end, end
end
fclose(fid);
fprintf('%d NADH/NADPH twin pairs, %d share at least one gene\n', n, nsame);
end

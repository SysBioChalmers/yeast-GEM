function m = unscreenedVariant(m, name)
% Model changes for each correction tested by unscreened. New reactions carry the prefix test_v_.
switch name
  case 'none'
  case 'dld3c'      % Dld3 is cytosolic and Dld2 mitochondrial: split r_4755 by compartment
    m = changeGrRules(m, 'r_4755', 'YDL178W');
    m = addTest(m, 'test_v_dld3c', 'pyruvate[c] + 2-hydroxyglutarate[c] => (R)-lactate[c] + 2-oxoglutarate[c]', ...
      'D-2-hydroxyglutarate:pyruvate transhydrogenase, cytosol (test)', 'YEL071W', 0, 1000);
  case 'dld3cJ'     % as dld3c, with D-lactate/H+ symport (Jen1, r_1136) import-only
    m = unscreenedVariant(m, 'dld3c'); m.lb(strcmp(m.rxns,'r_1136')) = 0;
  case 'frd1'       % cytosolic FMN-dependent fumarate reductase carries FRD1 only
    m = changeGrRules(m, 'r_1000', 'YEL047C');
  case 'frdClass'   % every fumarate reductase follows localisation: cytosol FRD1, mitochondrion OSM1
    m = changeGrRules(m, {'r_1000','r_0455'}, 'YEL047C');
    m = changeGrRules(m, 'r_0454', 'YJR051W');
  case 'faaAcs1'    % propionate-CoA ligase assigned to Acs1, the one yeast enzyme reported to use propionate
    m = changeGrRules(m, 'r_4679', 'YAL054C');
  case 'faaNone'    % propionate-CoA ligase without a gene
    m = noGenes(m, 'r_4679');
  case 'papNone'    % PAP transport across the mitochondrial inner membrane without a gene
    m = noGenes(m, 'r_1642');
  case {'pcd1','pcd1t'}   % r_0119 rewritten as peroxisomal Pcd1 CoA hydrolysis
    m = removeReactions(m, 'r_0119', false, false, false);
    m = addTest(m, 'test_v_pcd1', char("coenzyme A[p] + H2O[p] => adenosine 3',5'-bismonophosphate[p] + 2 H+[p] + pantetheine 4'-phosphate[p]"), ...
      'CoA diphosphatase, peroxisome (Pcd1, test)', 'YLR151C', 0, 1000);
    if strcmp(name, 'pcd1t')   % gene-less exits for both products
      m = addTest(m, 'test_pap_px', char("adenosine 3',5'-bismonophosphate[p] <=> adenosine 3',5'-bismonophosphate[c]"), 'PAP transport, peroxisome (test)', '', -1000, 1000);
      m = addTest(m, 'test_ppant_px', char("pantetheine 4'-phosphate[p] <=> pantetheine 4'-phosphate[c]"), '4''-phosphopantetheine transport, peroxisome (test)', '', -1000, 1000);
    end
  case {'acp','acpSrc'}   % r_0119 rewritten as Ppt2 phosphopantetheinyl transfer to mitochondrial apo-ACP
    m = removeReactions(m, 'r_0119', false, false, false);
    m = addTest(m, 'test_v_ppt2', char("coenzyme A[m] + apo-ACP[m] => adenosine 3',5'-bismonophosphate[m] + H+[m] + ACP1[m]"), ...
      'holo-[acyl-carrier-protein] synthase, mitochondrion (Ppt2, test)', 'YPL148C', 0, 1000);
    if strcmp(name, 'acpSrc')   % free apo-ACP supply, to see whether holo-ACP has any net use
      j = find(strcmp(m.metNames,'apo-ACP') & strcmp(m.comps(m.metComps),'m'));
      m = addExchangeRxns(m, 'in', j); m.rxns{end} = 'test_apoacp_src';
    end
  otherwise, error('unknown variant %s', name);
end
end

function m = noGenes(m, id)
% Remove the gene association of one reaction (changeGrRules does not take an empty rule).
i = strcmp(m.rxns, id); m.grRules(i) = {''}; m.rxnGeneMat(i,:) = 0;
end

function m = addTest(m, id, eqn, name, gr, lb, ub)
r.rxns = {id}; r.equations = {eqn}; r.rxnNames = {name}; r.lb = lb; r.ub = ub;
if ~isempty(gr), r.grRules = {gr}; end
m = addRxns(m, r, 3, [], true, true);
end

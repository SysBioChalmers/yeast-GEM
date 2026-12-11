function findDuplicatedRxns(model)
% findDuplicatedRxns
%   DEPRECATED. Use findDuplicateRxns(model), which returns the pairs.
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   Find and print reactions that have the same stoichiometry (forwards or
%   backwards).
%
%   model   genome-scale model
%
% Usage: findDuplicatedRxns(model)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['findDuplicatedRxns is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use findDuplicateRxns(model) instead.']);
end

pairs = findDuplicateRxns(model);
for k = 1:size(pairs,1)
    for i = pairs(k,:)
        constructEquations(model,model.rxns(i));
        disp(['Name: ' model.rxnNames{i} ' - GPR: ' model.grRules{i} ' - LB=' num2str(model.lb(i)) ' - UB=' num2str(model.ub(i))])
    end
    disp(" ")
end
end

function pairs = findDuplicatedRxns(model)
% findDuplicatedRxns
%   DEPRECATED. Use findDuplicateRxns(model).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   Find reactions that have the same stoichiometry (forwards or
%   backwards). Nothing is printed any more.
%
%   model   genome-scale model
%
%   pairs   the reaction indexes of each pair of duplicate reactions
%
% Usage: pairs = findDuplicatedRxns(model)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['findDuplicatedRxns is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use findDuplicateRxns(model) instead.']);
end

pairs = findDuplicateRxns(model);
end

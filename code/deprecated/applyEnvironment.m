function model = applyEnvironment(model,environment)
% applyEnvironment
%   DEPRECATED. Use applyYeastCondition(model,environment).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model          yeast-GEM model structure
%   environment    name of a file in data/conditions, without .yml, or the
%                  path to such a file
%
% Usage: model = applyEnvironment(model,environment)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['applyEnvironment is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use applyYeastCondition(model,environment) instead.']);
end
model = applyYeastCondition(model,environment);
end

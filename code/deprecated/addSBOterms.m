function model = addSBOterms(model)
% addSBOterms
%   DEPRECATED. Use assignSBOterms(model).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   Adds SBO terms to metabolites, reactions and genes that do not have
%   one. Unlike the original function, which assigned the pseudoreaction
%   terms to the last reaction only (a typo in its loop), all reactions
%   get them.
%
% Usage: model = addSBOterms(model)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['addSBOterms is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use assignSBOterms(model) instead.']);
end

model = assignSBOterms(model);
end

function model = addSBOterms(model)
% addSBOterms
%   DEPRECATED. Use assignSBOterms(model,struct('onlyLastReactionForPseudo',
%   true)) and add SBO:0000243 to the genes with editMiriam.
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   Adds SBO terms to metabolites, reactions and genes that do not have
%   one. Like the original function it assigns the pseudoreaction terms to
%   the last reaction only (a typo in the loop of the original).
%
% Usage: model = addSBOterms(model)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['addSBOterms is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use assignSBOterms(model,struct(''onlyLastReactionForPseudo'',true)) instead.']);
end

model = assignSBOterms(model,struct('onlyLastReactionForPseudo',true));
geneSBO = repmat({'SBO:0000243'},size(model.genes));    %Gene
model = editMiriam(model,'gene','all','sbo',geneSBO,'fill');
end

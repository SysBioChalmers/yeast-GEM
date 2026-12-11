function model = rescalePseudoReaction(model,metName,f)
% rescalePseudoReaction
%   DEPRECATED. Use scaleBiomassPseudoreaction(model,yeastBiomassConfig(),
%   component,factor), where the component 'lipid' is called
%   'lipid_backbone'. It rescales the lipid chain pseudoreaction as well.
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model      (struct) the yeast GEM
%   metName    (str) name of the component to rescale (e.g. "protein")
%   f          (float) factor to rescale with
%
% Usage: model = rescalePseudoReaction(model,metName,f)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['rescalePseudoReaction is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use scaleBiomassPseudoreaction(model,yeastBiomassConfig(),component,factor) instead.']);
end

if strcmp(metName,'lipid')
    metName = 'lipid_backbone';
end
model = scaleBiomassPseudoreaction(model,yeastBiomassConfig(),metName,f);
end

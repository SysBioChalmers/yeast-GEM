function model = rescalePseudoReaction(model,metName,f)
% rescalePseudoReaction
%   DEPRECATED. Use scaleBiomassPseudoreaction(model,yeastBiomassConfig(),
%   component,factor).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model      (struct) the yeast GEM
%   metName    (str) name of the component to rescale (e.g. "protein"). For
%              "lipid", both the lipid backbone and the lipid chain
%              pseudoreactions are rescaled, which RAVEN's function does
%              not do.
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

model = rescaleComponent(model,yeastBiomassConfig(),metName,f);
end

function model = rescaleComponent(model,cfg,metName,f)
switch metName
    case 'lipid'
        model = rescaleComponent(model,cfg,'lipid backbone',f);
        model = rescaleComponent(model,cfg,'lipid chain',f);
    case {'lipid backbone','lipid chain'}
        % RAVEN's component names cannot contain a space and the chain is
        % not a component (it does not add to the total), so do it here
        rxnPos = strcmp(model.rxnNames,[metName ' pseudoreaction']);
        for i = 1:length(model.mets)
            S_ir = model.S(i,rxnPos);
            if S_ir ~= 0 && ~strcmp(model.metNames{i},metName)
                model.S(i,rxnPos) = f*S_ir;
            end
        end
        Hc = strcmp(model.mets,cfg.proton_met);
        model.S(Hc,rxnPos) = 0;
        model.S(Hc,rxnPos) = -sum(model.S(:,rxnPos).*model.metCharges,'omitnan');
    otherwise
        model = scaleBiomassPseudoreaction(model,cfg,metName,f);
end
end

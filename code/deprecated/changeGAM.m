function model = changeGAM(model,GAM,NGAM)
% changeGAM
%   DEPRECATED. Use setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors),
%   with cfg = yeastBiomassConfig(), and 'ngamRxn' (cfg.ngam_rxn) and
%   'ngamValue' for NGAM.
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model   (struct) yeast-GEM model
%   GAM     (num) growth-associated maintenance, mmol ATP/gDCW
%   NGAM    (num, optional) non-growth associated maintenance, mmol
%           ATP/gDCW/h. Both bounds of the reaction are set to it.
%
% Usage: model = changeGAM(model,GAM,NGAM)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['changeGAM is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors) with cfg = yeastBiomassConfig() instead.']);
end

cfg = yeastBiomassConfig();
if nargin > 2
    model = setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors, ...
        'ngamRxn',cfg.ngam_rxn,'ngamValue',NGAM);
else
    model = setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors);
end
end

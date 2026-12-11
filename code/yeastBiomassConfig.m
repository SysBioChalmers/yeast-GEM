function cfg = yeastBiomassConfig()
% yeastBiomassConfig
%   Biomass layout of yeast-GEM in the form that RAVEN's biomass functions
%   (getBiomassFractions, scaleBiomassFraction, scaleBiomassPseudoreaction,
%   getGAM, setGAM) expect, read from data/yeastgem/biomass.yml (the file that
%   is also read by the Python yeastgem package). The identifiers of the
%   biomass reactions and metabolites therefore live in one place.
%
%   Requires RAVEN (parseYAML). The file is read once per MATLAB session; run
%   'clear yeastBiomassConfig' after editing it.
%
% Output:
%   cfg     struct with the fields
%             biomass_rxn     id of the biomass pseudoreaction
%             proton_met      id of cytosolic H+
%             ngam_rxn        id of the non-growth associated maintenance
%                             reaction
%             components      cell array of structs (name,
%                             pseudoreaction_name, mass_strategy and, where
%                             biomass.yml has them, metabolite_name and
%                             scale_with)
%             gam_cofactors   names of the metabolites that carry the GAM,
%                             for setGAM
%
% Usage: cfg = yeastBiomassConfig()

persistent cached
if ~isempty(cached)
    cfg = cached;
    return
end

codeDir = fileparts(mfilename('fullpath'));
ids = parseYAML(fullfile(codeDir,'..','data','yeastgem','biomass.yml'));

cfg = struct();
cfg.biomass_rxn   = ids.biomass_rxn;
cfg.proton_met    = ids.proton_met;
cfg.ngam_rxn      = ids.ngam_rxn;
cfg.gam_cofactors = transpose(ids.gam_cofactors(:));
cfg.components    = cell(numel(ids.biomass_components),1);
for i = 1:numel(ids.biomass_components)
    comp = ids.biomass_components{i};
    cfg.components{i} = struct( ...
        'name',                comp.name, ...
        'pseudoreaction_name', ids.pseudoreaction_names.(comp.name), ...
        'mass_strategy',       comp.mass_strategy);
    if isfield(comp,'metabolite_name')
        cfg.components{i}.metabolite_name = comp.metabolite_name;
    end
    if isfield(comp,'scale_with')
        cfg.components{i}.scale_with = comp.scale_with;
    end
end
cached = cfg;
end

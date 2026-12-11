function cfg = yeastBiomassConfig()
% yeastBiomassConfig
%   Biomass layout of yeast-GEM in the form that RAVEN's biomass functions
%   (getBiomassFractions, scaleBiomassFraction, scaleBiomassPseudoreaction,
%   getGAM, setGAM) expect, read from data/yeastgem/ids.yml (the file that
%   is also read by the Python yeastgem package). The identifiers of the
%   biomass reactions and metabolites therefore live in one place.
%
%   Requires RAVEN (parseYAML).
%
% Output:
%   cfg     struct with the fields
%             biomass_rxn     id of the biomass pseudoreaction
%             proton_met      id of cytosolic H+
%             components      cell array of structs (name,
%                             pseudoreaction_name, mass_strategy)
%             gam_cofactors   names of the metabolites that carry the GAM,
%                             for setGAM
%
% Usage: cfg = yeastBiomassConfig()

codeDir = fileparts(mfilename('fullpath'));
ids = parseYAML(fullfile(codeDir,'..','data','yeastgem','ids.yml'));

cfg = struct();
cfg.biomass_rxn   = ids.biomass_rxn;
cfg.proton_met    = ids.proton_met;
cfg.gam_cofactors = transpose(ids.gam_cofactors(:));
cfg.components    = cell(numel(ids.biomass_components),1);
for i = 1:numel(ids.biomass_components)
    comp = ids.biomass_components{i};
    cfg.components{i} = struct( ...
        'name',                comp.name, ...
        'pseudoreaction_name', ids.pseudoreaction_names.(comp.name), ...
        'mass_strategy',       comp.mass_strategy);
end
end

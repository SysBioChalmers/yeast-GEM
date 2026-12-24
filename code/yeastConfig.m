function cfg = yeastConfig()
% yeastConfig
%   Identifiers and layouts of yeast-GEM, read from data/yeastgem/config.yml
%   (the file that is also read by the Python yeastgem package). The
%   structure has the fields that RAVEN's biomass functions
%   (getBiomassFractions, scaleBiomassFraction, scaleBiomassPseudoreaction,
%   getGAM, setGAM) expect, so it can be passed to them directly.
%
%   Requires RAVEN (parseYAML). The file is read once per MATLAB session; run
%   'clear yeastConfig' after editing it.
%
% Output:
%   cfg     struct with the fields
%             biomass_rxn     id of the biomass pseudoreaction
%             proton_met      id of cytosolic H+
%             ngam_rxn        id of the non-growth associated maintenance
%                             reaction
%             components      cell array of structs (name,
%                             pseudoreaction_name, mass_strategy and, where
%                             config.yml has them, metabolite_name and
%                             scale_with)
%             metabolite_mass cell array of structs (id, mass in g/mol) for
%                             metabolites in mmol/gDW among the lipid backbones
%             gam_cofactors   names of the metabolites that carry the GAM,
%                             for setGAM
%
% Usage: cfg = yeastConfig()

persistent cached
if ~isempty(cached)
    cfg = cached;
    return
end

codeDir = fileparts(mfilename('fullpath'));
ids = parseYAML(fullfile(codeDir,'..','data','yeastgem','config.yml'));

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
cfg.metabolite_mass = cell(0,1);
if isfield(ids,'metabolite_mass')
    given = ids.metabolite_mass;
    for i = 1:numel(given)
        cfg.metabolite_mass{i,1} = struct('id',given{i}.id,'mass',given{i}.mass);
    end
end
cached = cfg;
end

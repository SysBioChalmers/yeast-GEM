function model = applyYeastCondition(model,environment)
% applyYeastCondition
%   Applies an environment (medium, oxygen availability, nitrogen source,
%   ...) to yeast-GEM, as defined in data/conditions/<environment>.yml.
%   The same files are read by the Python yeastgem.conditions.apply.
%
%   The function finds the file and applies it with RAVEN's applyCondition,
%   which documents the steps and the keys of the file (prelude,
%   cofactor_pseudoreaction, biomass_stoichiometry_delta, bounds,
%   expected_uptake_count).
%
%   The amino acid composition of the protein pseudoreaction is not part of
%   an environment. To use the anaerobic composition of Bjorkeroth et al.
%   (2020), call changeAminoAcidRatio(model,false) separately.
%
% Input:
%   model           yeast-GEM model structure
%   environment     name of a file in data/conditions, without .yml
%                   (e.g. 'anaerobic', 'minimal_Y6', 'glycine_nitrogen',
%                   'nitrogen_limitation', 'carnitine'), or the path to
%                   such a file
%
% Output:
%   model           model with the environment applied
%
% Usage: model = applyYeastCondition(model,environment)

environment = char(environment);
if isfile(environment)
    envFile = environment;
else
    codeDir = fileparts(mfilename('fullpath'));
    envFile = fullfile(codeDir,'..','data','conditions',[environment '.yml']);
    if ~isfile(envFile)
        error('applyYeastCondition:unknownEnvironment', ...
            'No environment file %s.', envFile);
    end
end
if isfield(model,'unconstrained') && any(model.unconstrained)
    error('applyYeastCondition:boundaryMets', ...
        'Models with boundary metabolites (model.unconstrained) are not supported.');
end
model = applyCondition(model,envFile);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [model,GAM] = fitGAM(model,plotFitting)
%
% Fit the growth-associated maintenance (GAM) to the glucose, oxygen and
% carbon dioxide exchange of the aerobic chemostats of van Hoek et al. 1998.
% At every measured dilution rate the growth rate is fixed and the glucose
% uptake minimised; GAM is the value that gives the smallest sum of squared
% relative errors of the three exchange fluxes. The fit is done by RAVEN's
% fitParameters, with the position of GAM in the biomass reaction taken from
% yeastBiomassConfig (the coefficients of the cofactors of cfg.gam_cofactors).
%
%   model        yeast-GEM model with the GAM term in its biomass reaction
%   plotFitting  true to plot the measured and fitted fluxes (default false)
%
%   model        model with the fitted GAM
%   GAM          fitted GAM (mmol/gDW)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [model,GAM] = fitGAM(model,plotFitting)

if nargin<2
    plotFitting = false;
end

funcDir = fileparts(mfilename('fullpath'));
cfg = yeastBiomassConfig();

%Load chemostat data: dilution rate, glucose and oxygen uptake, CO2 production.
expData = readmatrix(fullfile(funcDir,'..','..','data','physiology','chemostatData_VanHoek1998.tsv'), ...
                     'FileType','text','Delimiter','\t','NumHeaderLines',1);
D = expData(:,1);
%Exchange fluxes are negative for uptake: the same sign as in the model.
measured = expData(:,2:4).*[-1 -1 1];

%Reactions: the growth rate is fixed to the dilution rate, and the glucose
%uptake (limited to 10 mmol/gDW/h) is minimised, which makes the uptake the
%one the model needs for that growth rate.
growthRxn = model.rxns(strcmp(model.rxnNames,'growth'));
fitRxns   = [model.rxns(strcmp(model.rxnNames,'D-glucose exchange')); ...
             model.rxns(strcmp(model.rxnNames,'oxygen exchange')); ...
             model.rxns(strcmp(model.rxnNames,'carbon dioxide exchange'))];
model = setParam(model,'lb',fitRxns(1),-10);
objective = setParam(model,'obj',fitRxns(1),1);

%Position of GAM in the stoichiometric matrix: the coefficients of the GAM
%cofactors in the biomass reaction, found as setGAM does; the substrates (ATP,
%water) have a negative coefficient.
biomassIdx = find(strcmp(model.rxns,cfg.biomass_rxn));
metIdx = find(model.S(:,biomassIdx) ~= 0 & ismember(model.metNames,cfg.gam_cofactors));
if isempty(metIdx)
    error('fitGAM:noGamTerm','%s has none of the GAM cofactors.',cfg.biomass_rxn);
end
pos.position   = {sub2ind(size(model.S),metIdx,repmat(biomassIdx,numel(metIdx),1))};
pos.isNegative = {full(model.S(metIdx,biomassIdx)) < 0};

GAM = fitParameters(objective,growthRxn,D,fitRxns,measured,pos, ...
                    'initialGuess',50,'plotFitting',plotFitting);
if plotFitting
    title('GAM fitting for growth on glucose minimal media')
    xlabel('Dilution rate [1/h]')
    ylabel('Exchange fluxes [mmol/gDWh]')
end

disp(['GAM = ' num2str(GAM) ' mmol/gDW'])
model = setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors);
end

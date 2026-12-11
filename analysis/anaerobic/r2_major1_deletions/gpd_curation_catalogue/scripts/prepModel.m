function model = prepModel(glc)
% Anaerobic 9.1.2 model with glucose uptake up to glc.
ws = initGpdWs();
s = load(fullfile(ws,'gpd','m912an.mat')); model = s.model;
if nargin < 1, glc = 19.1; end
model.lb(strcmp(model.rxns,'r_1714')) = -glc;
end

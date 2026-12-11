function [X,P,C,R,D,L,I,F] = sumBioMass(model,dispOutput)
% sumBioMass
%   DEPRECATED. Use getBiomassFractions(model,yeastBiomassConfig()).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model         (struct) yeast-GEM model
%   dispOutput    (ignored) the fractions are no longer displayed
%
%   X total, P protein, C carbohydrate, R RNA, D DNA, L lipid backbone,
%   I ion, F cofactor (all in g/gDW)
%
% Usage: [X,P,C,R,D,L,I,F] = sumBioMass(model)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['sumBioMass is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use getBiomassFractions(model,yeastBiomassConfig()) instead.']);
end

f = getBiomassFractions(model,yeastBiomassConfig());
X = f.total;
P = f.protein;
C = f.carbohydrate;
R = f.RNA;
D = f.DNA;
L = f.lipid_backbone;
I = f.ion;
F = f.cofactor;
end

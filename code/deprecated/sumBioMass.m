function [X,P,C,R,D,L,I,F] = sumBioMass(model,dispOutput)
% sumBioMass
%   DEPRECATED. Use getBiomassFractions(model,yeastBiomassConfig()).
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model         (struct) yeast-GEM model
%   dispOutput    (bool, optional) display the fractions (default = true)
%
%   X total, P protein, C carbohydrate, R RNA, D DNA, L lipid backbone,
%   I ion, F cofactor (all in g/gDW)
%
% Usage: [X,P,C,R,D,L,I,F] = sumBioMass(model,dispOutput)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['sumBioMass is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use getBiomassFractions(model,yeastBiomassConfig()) instead.']);
end

if nargin < 2
    dispOutput = true;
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

if dispOutput
    disp(['P -> ' num2str(P) ' g/gDW'])
    disp(['C -> ' num2str(C) ' g/gDW'])
    disp(['R -> ' num2str(R) ' g/gDW'])
    disp(['D -> ' num2str(D) ' g/gDW'])
    disp(['L -> ' num2str(L) ' g/gDW'])
    disp(['I -> ' num2str(I) ' g/gDW'])
    disp(['F -> ' num2str(F) ' g/gDW'])
    disp(['X -> ' num2str(X) ' gDW/gDW'])
    sol = solveLP(model,1);
    disp(['Growth = ' num2str(sol.f) ' 1/h'])
    disp(' ')
end
end

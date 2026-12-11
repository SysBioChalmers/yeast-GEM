function [mu, sol, m] = koGrowth(model, genes, pfba)
% Maximal growth after deleting genes (bounds of blocked reactions set to 0).
if nargin < 3, pfba = false; end
m = model;
if ~isempty(genes), m = removeGenes(m, genes); end
sol = solveLP(m, double(pfba));
if isempty(sol.x), mu = 0; else, mu = sol.x(strcmp(m.rxns,'r_2111')); end
end

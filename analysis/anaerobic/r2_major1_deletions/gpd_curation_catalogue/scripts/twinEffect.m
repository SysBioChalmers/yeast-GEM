function twinEffect(bg)
% Effect of removing either twin of each NADH/NADPH pair on wt, gpd1 gpd2 and gpp1 gpp2.
ws = initGpd(); T = readtable(fullfile(ws,'gpd','twins.tsv'), 'FileType','text', 'Delimiter','\t', 'TextType','char');
model = applyMods(prepModel(20), classMods(bg)); P = lpSetup(model); lb0 = model.lb; ub0 = model.ub;
kd = @(g) (lambda(removeGenes(model, g), lb0, ub0));
mg = kd({'YDL022W','YOL059W'}); mp = kd({'YIL053W','YER062C'});
run = @(lb, ub) [lpGrowth(P, lb, ub), lpGrowth(P, lb.*~mg, ub.*~mg), lpGrowth(P, lb.*~mp, ub.*~mp)];
b = run(lb0, ub0); fprintf('background %s: wt %.4f gpd12 %.2f gpp12 %.2f\n', bg, b(1), b(2)/b(1), b(3)/b(1));
fprintf('%-3s %-5s %-7s remove-NADH: wt  gpd12 gpp12 | %-7s remove-NADPH: wt  gpd12 gpp12\n','pr','same','NADH','NADPH');
for k = 1:height(T)
  ih = strcmp(model.rxns, T.nadh{k}); ip = strcmp(model.rxns, T.nadph{k});
  a = run(lb0.*~ih, ub0.*~ih); c = run(lb0.*~ip, ub0.*~ip);
  fprintf('%-3d %-5d %-7s %.4f %.2f %.2f | %-7s %.4f %.2f %.2f\n', T.pair(k), T.sameGenes(k), T.nadh{k}, a(1), a(2)/a(1), a(3)/a(1), T.nadph{k}, c(1), c(2)/c(1), c(3)/c(1));
end
end
function z = lambda(mk, lb0, ub0)
z = mk.lb == 0 & mk.ub == 0 & ~(lb0 == 0 & ub0 == 0);
end

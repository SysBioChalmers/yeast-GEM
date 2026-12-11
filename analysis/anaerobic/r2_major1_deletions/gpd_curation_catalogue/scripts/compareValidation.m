function compareValidation(tags)
ws = initGpdWs();
b = load(fullfile(ws,'gpd','validate_base.mat')); B = b.R;
fprintf('%-5s %8s %8s %-18s %8s %4s %8s %8s\n','set','R2','essAcc','TP/TN/FN/FP','fluxMFE','unp','exchMRE','NH4/ATP');
for t = [{'base'} tags]
  s = load(fullfile(ws,'gpd',['validate_' t{1} '.mat'])); R = s.R;
  fprintf('%-5s %8.4f %8.4f %-18s %8.4f %4d %8.4f %8.3f\n', t{1}, R.growthR2, R.essAcc, sprintf('%d/%d/%d/%d',R.essCounts), R.fluxMFE, R.fluxUnpred, R.exchMRE, R.nh4PerATPase);
end
conds = fieldnames(B.ko);
for t = tags
  s = load(fullfile(ws,'gpd',['validate_' t{1} '.mat'])); R = s.R;
  for c = conds'
    lb = B.ko.(c{1}) < 1e-6; lc = R.ko.(c{1}) < 1e-6;
    nowLethal = B.koGenes(~lb & lc); nowViable = B.koGenes(lb & ~lc);
    big = abs(R.ko.(c{1}) - B.ko.(c{1})) > 0.05 & ~(xor(lb,lc));
    fprintf('[%s] %-12s newly lethal: %s | newly viable: %s | ratio change >0.05: %s\n', t{1}, c{1}, strjoin(nowLethal',' '), strjoin(nowViable',' '), strjoin(B.koGenes(big)',' '));
  end
end
end

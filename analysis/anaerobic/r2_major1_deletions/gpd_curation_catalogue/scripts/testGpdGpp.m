function testGpdGpp(names)
initGpd();
strains = {'wt',{}; 'gpd1',{'YDL022W'}; 'gpd2',{'YOL059W'}; 'gpd1 gpd2',{'YDL022W','YOL059W'}; 'gpp1',{'YIL053W'}; 'gpp2',{'YER062C'}; 'gpp1 gpp2',{'YIL053W','YER062C'}};
fprintf('%-6s %4s', 'set', 'n'); fprintf(' %9s', strains{:,1}); fprintf('  (anaerobic, glucose 20; ratio to wt for mutants)\n');
for k = 1:numel(names)
  if strcmp(names{k},'base'), mods = {}; else, mods = classMods(names{k}); end
  m = applyMods(prepModel(20), mods);
  v = zeros(1,size(strains,1));
  for s = 1:size(strains,1), v(s) = koGrowth(m, strains{s,2}); end
  fprintf('%-6s %4d %9.4f', names{k}, numel(mods), v(1)); fprintf(' %9.2f', v(2:end)/v(1)); fprintf('\n');
end
end

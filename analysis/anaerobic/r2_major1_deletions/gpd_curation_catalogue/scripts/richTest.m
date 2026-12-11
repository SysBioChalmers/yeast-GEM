function richTest()
ws = initGpd(); s = load(fullfile(ws,'gpd','m912aer.mat'));
ald = {'r_4678:fwd','r_4718:fwd','r_4303:fwd','r_4304:fwd','r_0673:fwd'};
sets = {'base',{}; 'C1',{'r_0546','r_4678:fwd'}; 'C1 full loop fix',{'r_0546','r_4678:fwd','r_4679:fwd','r_4571'}; 'C2',{'r_1173:fwd','r_4659'}; 'C3',[{'r_0546','r_1173:fwd','r_4659'} ald]};
d = {'YDL022W','YOL059W'};
for k = 1:size(sets,1)
  m = applyMods(s.model, sets{k,2});
  rich = setParam(applyEnvironment(completeY7(m),'anaerobic'),'lb','r_1714',-20);
  ymin = setParam(applyEnvironment(m,'anaerobic'),'lb','r_1714',-20);
  fprintf('%-18s anaerobic minimal: wt %.4f dko %.4f | anaerobic complete (Y7): wt %.4f dko %.4f\n', sets{k,1}, koGrowth(ymin,{}), koGrowth(ymin,d), koGrowth(rich,{}), koGrowth(rich,d));
end
end

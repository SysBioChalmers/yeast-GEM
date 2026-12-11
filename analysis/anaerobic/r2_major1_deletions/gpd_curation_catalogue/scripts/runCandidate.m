function runCandidate(tag)
ald = {'r_4678:fwd','r_4718:fwd','r_4303:fwd','r_4304:fwd','r_0673:fwd'};
switch tag
  case 'base', mods = {};
  case 'C1',  mods = {'r_0546','r_4678:fwd'};
  case 'C1b', mods = [{'r_0546','r_4679:fwd','r_4571'} ald];
  case 'C2',  mods = {'r_1173:fwd','r_4659'};
  case 'C3',  mods = [{'r_0546','r_4679:fwd','r_4571','r_1173:fwd','r_4659'} ald];
end
strainPanel(tag, mods);
validate(tag, mods);
end

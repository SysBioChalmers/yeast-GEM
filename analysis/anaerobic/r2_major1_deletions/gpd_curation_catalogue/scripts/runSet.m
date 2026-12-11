function runSet(tag)
% Remaining B/C pairs from the complete pair screen, on the T background.
switch tag
  case 'Bpdc', extra = {'r_1040','r_4651'};          % block Gly1 + block Pdc 2-oxobutanoate->propanal
  case 'Badh', extra = {'r_1040','r_4652'};          % block Gly1 + block Adh propanal->propanol
  case 'Cpdc', extra = {'r_1173:fwd','r_4651'};      % glycine symporter uptake-only + block Pdc
  case 'Cadh', extra = {'r_1173:fwd','r_4652'};      % glycine symporter uptake-only + block Adh
end
mods = [classMods('T') extra];
strainPanel(tag, mods);
validate(tag, mods);
end

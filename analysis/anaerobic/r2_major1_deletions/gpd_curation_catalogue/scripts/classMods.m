function mods = classMods(name)
% Class-wide thermodynamic curations (directions as written in 9.1.2).
ald = {'r_0672','r_0673','r_4291','r_4292','r_4295','r_4297','r_4298','r_4299','r_4300','r_4301','r_4302','r_4303','r_4304','r_4305','r_4306','r_4307','r_4678','r_4718','r_4719'};
acs = {'r_0399','r_0400','r_0402','r_0410','r_0412','r_2194','r_2195','r_2196','r_2197','r_2198','r_2199','r_2200','r_2201','r_2202','r_2203','r_2204','r_2205','r_2206','r_2207','r_2208','r_2209','r_2210','r_2211','r_2212','r_2213','r_2214','r_2215','r_2216','r_2217','r_2218','r_4164','r_4679'};
other = {'r_0208','r_0769'};
fwd = @(c) cellfun(@(r) [r ':fwd'], c, 'uni', 0);
switch name
  case 'ALD',  mods = fwd(ald);
  case 'ACS',  mods = fwd(acs);
  case 'T',    mods = [fwd(ald) fwd(acs) {'r_4571'}];
  case 'T+',   mods = [fwd(ald) fwd(acs) fwd(other) {'r_4571'}];
  case 'C1c',  mods = [{'r_0546'} fwd(ald) fwd(acs) {'r_4571'}];
  case 'C1c+', mods = [{'r_0546'} fwd(ald) fwd(acs) fwd(other) {'r_4571'}];
end
end

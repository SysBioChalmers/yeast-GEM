function runSupported(tag)
% Repository validation of the supported set S ('S') or S without the Oac1 malate restriction ('Snooac').
initGpd(); s = load(fullfile(initGpdWs(),'gpd','supportedSet.mat')); mods = s.S;
if strcmp(tag,'Snooac'), mods = setdiff(mods, {'r_4784:fwd'}, 'stable'); end
validate(tag, mods);
end

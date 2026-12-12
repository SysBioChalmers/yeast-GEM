function runUnscreened(names)
% Repository validation of unscreened variants on 9.1.2; results are saved as validate_V_<name>.mat.
initGpd();
for k = 1:numel(names)
  validate(['V_' names{k}], {}, @(m) unscreenedVariant(m, names{k}));
end
end

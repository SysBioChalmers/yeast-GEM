function model = scaleBioMass(model,component,new_value,balance_out,dispOutput)
% scaleBioMass
%   DEPRECATED. Use scaleBiomassFraction(model,yeastBiomassConfig(),
%   component,newValue,'balanceOut',balanceOut), where the component 'lipid'
%   is called 'lipid_backbone'.
%
%   Wrapper that is kept so that existing scripts keep working; it will be
%   removed in a future version of yeast-GEM.
%
%   model           (struct) yeast-GEM model
%   component       (string) biomass component to change: 'carbohydrate',
%                   'protein', 'lipid', 'RNA', 'DNA', 'ion' or 'cofactor'
%   new_value       (num) new total fraction for the component
%   balance_out     (string, optional) component that is changed to balance
%                   the biomass to 1 g/gDCW (default = empty, no scaling)
%   dispOutput      (ignored) the composition is no longer displayed
%
% Usage: model = scaleBioMass(model,component,new_value,balance_out)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['scaleBioMass is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use scaleBiomassFraction(model,yeastBiomassConfig(),component,newValue,''balanceOut'',balanceOut) instead.']);
end

if nargin < 4
    balance_out = '';
end
model = scaleBiomassFraction(model,yeastBiomassConfig(),lipidToBackbone(component),new_value, ...
    'balanceOut',lipidToBackbone(balance_out));
end

function name = lipidToBackbone(name)
% 'lipid' is the name that the old functions used for the lipid backbone
if strcmp(name,'lipid')
    name = 'lipid_backbone';
end
end

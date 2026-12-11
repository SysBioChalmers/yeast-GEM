function model = scaleBioMass(model,component,new_value,balance_out,dispOutput)
% scaleBioMass
%   DEPRECATED. Use scaleBiomassFraction(model,yeastBiomassConfig(),
%   component,newValue,'balanceOut',balanceOut).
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
%   dispOutput      (bool, optional) display the fractions (default = true)
%
% Usage: model = scaleBioMass(model,component,new_value,balance_out,dispOutput)

persistent warned
if isempty(warned)
    warned = true;
    warning('yeastGEM:deprecated', ...
        ['scaleBioMass is deprecated and will be removed in a future version of ' ...
         'yeast-GEM. Use scaleBiomassFraction(model,yeastBiomassConfig(),component,newValue,''balanceOut'',balanceOut) instead.']);
end

if nargin < 5
    dispOutput = true;
end
if nargin < 4
    balance_out = '';
end
cfg = yeastBiomassConfig();

f = getBiomassFractions(model,cfg);
f.lipid = f.lipid_backbone;     % 'lipid' is the backbone mass, as before
model = rescaleComponent(model,cfg,component,new_value/f.(component));

if ~isempty(balance_out)
    f = getBiomassFractions(model,cfg);
    f.lipid = f.lipid_backbone;
    model = rescaleComponent(model,cfg,balance_out, ...
        (f.(balance_out) + (1-f.total))/f.(balance_out));
end

if dispOutput
    sumBioMass(model,true);
end
end

function model = rescaleComponent(model,cfg,component,f)
% 'lipid' is the lipid backbone and the lipid chain together, which RAVEN's
% scaleBiomassPseudoreaction does not do
if strcmp(component,'lipid')
    for name = {'lipid backbone','lipid chain'}
        rxnPos = strcmp(model.rxnNames,[name{1} ' pseudoreaction']);
        for i = 1:length(model.mets)
            S_ir = model.S(i,rxnPos);
            if S_ir ~= 0 && ~strcmp(model.metNames{i},name{1})
                model.S(i,rxnPos) = f*S_ir;
            end
        end
        Hc = strcmp(model.mets,cfg.proton_met);
        model.S(Hc,rxnPos) = 0;
        model.S(Hc,rxnPos) = -sum(model.S(:,rxnPos).*model.metCharges,'omitnan');
    end
else
    model = scaleBiomassPseudoreaction(model,cfg,component,f);
end
end

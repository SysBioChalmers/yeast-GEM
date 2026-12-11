function model = saveYeastModel(model,upDATE,allowNoGrowth,binaryFiles)
% saveYeastModel
%   DEPRECATED. Use saveYeastYaml for a routine curation save (writes
%   model/yeast-GEM.yml only), or saveYeastYaml with its formats input for
%   a local build (also writes .xml/.txt/.xlsx/.mat).
%
%   Kept as a shim for external code that still calls this name. Forwards
%   to saveYeastYaml with the formats that the original saveYeastModel
%   wrote: .xml and .txt, and .xlsx and .mat when binaryFiles is true.
%
% Inputs:
%   model           (struct) model to save. Preferably RAVEN format,
%                   although COBRA format is also allowed, but some
%                   fields might be lost in the conversion.
%   upDATE          unused (kept for call-signature compatibility).
%   allowNoGrowth   (bool, opt) if saving should be allowed whenever the
%                   model cannot grow, returning a warning (default true),
%                   otherwise will error.
%   binaryFiles     (bool, opt) if the model should also be stored in
%                   binary file formats (= xlsx and mat).
%
% Usage: model = saveYeastModel(model,upDATE,allowNoGrowth,binaryFiles)

warning(['saveYeastModel is deprecated; use saveYeastYaml for a routine '...
    'curation save, or saveYeastYaml with its formats input to write .xml/.txt/.xlsx/.mat.'])

if nargin < 3 || isempty(allowNoGrowth)
    allowNoGrowth = true;
end
if nargin < 4 || isempty(binaryFiles)
    binaryFiles = false;
end

if binaryFiles
    formats = {'xml','txt','xlsx','mat'};
else
    formats = {'xml','txt'};
end

model = saveYeastYaml(model,allowNoGrowth,false,formats);
end

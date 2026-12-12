function setupYeastGEM(persist)
% setupYeastGEM
%   Adds the MATLAB functions of yeast-GEM to the MATLAB path and checks
%   that RAVEN is available.
%
% Input:
%   persist     logical, true to store the path with savepath so that it
%               remains after MATLAB restarts (optional, default false)
%
% The folders code, code/modelCuration, code/modelTests, code/missingFields
% and code/otherChanges are added. code/deprecated and code/python are not.
%
% Usage: setupYeastGEM(persist)

if nargin<1
    persist = false;
end

rootFolder = fileparts(mfilename('fullpath'));
codeFolder = fullfile(rootFolder,'code');
folders = {codeFolder, ...
           fullfile(codeFolder,'modelCuration'), ...
           fullfile(codeFolder,'modelTests'), ...
           fullfile(codeFolder,'missingFields'), ...
           fullfile(codeFolder,'otherChanges')};
for i = 1:numel(folders)
    addpath(folders{i});
end
fprintf('Added %d yeast-GEM folders to the MATLAB path.\n',numel(folders));

if persist
    if savepath == 0
        disp('Path saved.');
    else
        warning('setupYeastGEM:savepath','The path could not be saved. Check write permission for pathdef.m.');
    end
end

% RAVEN 3.0.0b4 or later provides the functions called by loadYeastYaml,
% saveYeastYaml and applyYeastCondition.
if isempty(which('readYAMLmodel')) || isempty(which('curateModelFromTables'))
    warning('setupYeastGEM:noRaven',['RAVEN 3.0.0b4 or later was not found on the path. ' ...
        'Follow the instructions at https://raven-docs.readthedocs.io/en/latest/installation/raven.html and run checkInstallation.']);
else
    disp('RAVEN found.');
end
end

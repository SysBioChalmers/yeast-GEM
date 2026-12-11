%% TEMPLATE FOR A CURATION SCRIPT. COPY THIS FILE TO
% code/modelCuration/issue<number>_<short_name>.m, NAMED AFTER THE ISSUE (OR
% THE PULL REQUEST) THAT IT RESOLVES, REMOVE THIS CAPITALISED PARAGRAPH AND
% FILL IN THE PARTS IN <ANGLE BRACKETS>. SEE "Record the change" IN
% .github/CONTRIBUTING.md FOR WHEN A SCRIPT IS NEEDED.

% <Issue #number>: <one-line description of the curation>
%
% <What the script changes and why, with the references that support it.>
%
% Run on model/yeast-GEM.yml of the branch that the pull request targets,
% this script gives model/yeast-GEM.yml of the pull request. Data that only
% this script reads are in data/modelCuration/<name of this script>/.

model = loadYeastYaml();
dataDir = fullfile(fileparts(mfilename('fullpath')),'..','..','data', ...
    'modelCuration',mfilename);

%% <First step of the curation>
% Example: add or update metabolites, reactions and genes from tables. The
% four VolPolyP*.tsv files in data/modelCuration/v8_6_3 show their format;
% pass 'none' for a table that is not needed.
model = curateMetsRxnsGenes(model, ...
    fullfile(dataDir,'metsInfo.tsv'), ...
    fullfile(dataDir,'genesInfo.tsv'), ...
    fullfile(dataDir,'rxnsCoeffs.tsv'), ...
    fullfile(dataDir,'rxnsInfo.tsv'));

%% <Next step>
% Example: change the bounds of reactions.
model = setParam(model,'lb',{'r_0000','r_0001'},-1000);

%% Save the model
saveYeastYaml(model);

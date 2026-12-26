function model = addYMDBconcentrations(model,downloadYMDB)
% addYMDBconcentrations
%   Adds the intracellular metabolite concentrations of the Yeast Metabolome
%   Database (YMDB) to model.metConcs, a structure with the vectors 'mean',
%   'max' and 'min' (uM, NaN for metabolites without data). The data are read
%   from data/databases/YMDBconcentrations.csv and matched to the model
%   metabolites by ChEBI identifier first, then by KEGG compound identifier,
%   and finally, for the metabolites that remain, by metabolite name (case
%   insensitive). A metabolite takes the data of its first match. All
%   compartments of a matched metabolite get the same values. The field
%   metConcs is not kept when the model is exported in any model format.
%
%   model           model structure with metMiriams
%   downloadYMDB    if true, the data are downloaded from YMDB and processed,
%                   which takes hours; otherwise the existing file is used
%                   (opt, default false)
%
% Usage: model = addYMDBconcentrations(model,downloadYMDB)

if nargin<2
    downloadYMDB = false;
end
dataFile = ymdbFile();
if downloadYMDB || ~isfile(dataFile)
    downloadYMDBdata();
end

data = readtable(dataFile,'TextType','char');
nMets = numel(model.metNames);
metConcs.mean = nan(nMets,1);
metConcs.max  = nan(nMets,1);
metConcs.min  = nan(nMets,1);

miriam = extractMiriam(model.metMiriams,{'chebi','kegg.compound'});
queries = {miriam(:,1), data.chebi, 'ChEBI'; ...
           miriam(:,2), data.kegg,  'KEGG'; ...
           lower(model.metNames), lower(data.metNames), 'name'};
for i = 1:size(queries,1)
    query = queries{i,1};
    query(cellfun(@isempty,query)) = {'###'}; % empty identifiers never match
    [found,row] = ismember(query,queries{i,2});
    found = found & isnan(metConcs.mean);
    metConcs.mean(found) = data.mean(row(found));
    metConcs.max(found)  = data.max(row(found));
    metConcs.min(found)  = data.min(row(found));
    fprintf('%d metabolites matched by %s.\n',nnz(found),queries{i,3});
end

fprintf('In total, %d metabolites have concentration data.\n',nnz(~isnan(metConcs.mean)));
model.metConcs = metConcs;
end

function dataFile = ymdbFile()
dataFile = fullfile(fileparts(mfilename('fullpath')),'..','..','data','databases','YMDBconcentrations.csv');
end

function downloadYMDBdata()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% downloadYMDBdata
% Downloads metabolite concentrations from YMDB and stores all data in
% data/databases/YMDBconcentrations.csv. Uses ProgressBar2 from RAVEN for
% reporting progress.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

raw = transpose(char(webread('https://www.ymdb.ca/compounds.csv?compound_quantified=1')));
IDs = strsplit(raw,'\n')';
IDs(1) = [];
IDs(cellfun(@isempty,IDs))=[];
IDs = regexp(IDs,'^YMDB\d{5}','match');

ymdbNum = numel(IDs);
YMDBmax = zeros(ymdbNum,1);
YMDBmin = zeros(ymdbNum,1);
YMDBavg = zeros(ymdbNum,1);
YMDBdat = cell(ymdbNum,1);
metName = cell(ymdbNum,1);
KEGGid = cell(ymdbNum,1);
KEGGid(:) = {''};
CHEBIid = cell(ymdbNum,1);
CHEBIid(:) = {''};
showProgress = exist('ProgressBar2','file');
if showProgress
    PB = ProgressBar2(ymdbNum,'Downloading from YMDB','gui');
end
parfor i=1:ymdbNum
    cmp = IDs{i};
    url = ['https://www.ymdb.ca/compounds/',cmp{1}];
    success = false;
    raw = ''; out='';
    try
        raw = webread(url);
        success = true;
    catch
        fprintf('Failed to download %s\n',IDs{i}{1})
    end
    if success
        concStart = strfind(raw,'Intracellular Concentration');
        concEnd   = strfind(raw,'Extracellular Concentration');
        if numel(concStart)>1
            out=raw(concStart(2):concEnd);
            out=strsplit(out,'<td>');
            numData = (numel(out)-2)/5;
        else
            numData = -1000;
        end
        if numData < 1 && numData > -1000
            concEnd   = strfind(raw,'Conversion Details Here');
            out=raw(concStart(2):concEnd);
            out=strsplit(out,'<td>');
            numData = (numel(out)-2)/5;
        end
        if numData > 0
            out(1)=[];
            concStart = 1:5:((numData-1)*5+1);
            concData = out(concStart)';
            concData = regexprep(concData,' <\/td>','');
            measData = regexp(concData,'^[\d\.]+','match');
            measData = cellstr([measData{:}]);
            measData = cellfun(@str2num,measData);
            errorData = regexp(concData,' [\d\.]+','match');
            errorData = cellstr([errorData{:}]);
            errorData = cellfun(@str2num,errorData);
            maxConc = max(measData+errorData);
            minConc = min(measData-errorData);
            meanConc = mean(measData);

            concData = regexprep(concData,'&plusmn;','+/-');
            concData = regexprep(concData,'&#181;','u');
            YMDBdat{i} = strjoin(concData,'; ');

            metName(i) = regexp(raw,'Name<\/th><td>(.+)<\/td><\/tr><tr><th>Species','tokens');

            keggQ = '.*http\:\/\/www\.genome\.jp\/dbget-bin\/www_bget\?cpd\:(C\d{5}).*';
            tmpK = regexp(raw,keggQ,'tokens');
            if ~isempty(tmpK)
                KEGGid(i,1) = tmpK{1};
            end

            tmpC = regexp(raw,'chebiId=(\d+)','tokens');
            if ~isempty(tmpC)
                CHEBIid(i,1) = append('CHEBI:',tmpC{1});
            end

            YMDBmax(i) = maxConc;
            YMDBmin(i) = minConc;
            YMDBavg(i) = meanConc;
        else
            fprintf('Failed to extract %s\n',IDs{i}{1})
        end
    end
    if showProgress
        count(PB)
    end
end

noData = cellfun(@isempty,metName);

metConcs = [IDs(~noData),metName(~noData),CHEBIid(~noData),KEGGid(~noData),num2cell(YMDBavg(~noData)),num2cell(YMDBmax(~noData)),num2cell(YMDBmin(~noData)),YMDBdat(~noData)];
metConcs = [{'IDs','metNames','chebi','kegg','mean','max','min','concs'};metConcs];
metConcs = cell2table(metConcs);
writetable(metConcs, ymdbFile(), 'FileType', 'text', 'WriteVariableNames',false);
end

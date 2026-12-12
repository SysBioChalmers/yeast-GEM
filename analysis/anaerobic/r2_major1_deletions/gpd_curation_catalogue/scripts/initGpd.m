function ws = initGpd()
% Path set-up for the gpd1 gpd2 curation screen.
ws = getenv('GPD_WS');  % workspace with ygem912/, raven_b3/ and gpd/ (see HANDOVER.md)
if isempty(ws), error('Set the GPD_WS environment variable, see HANDOVER.md'); end
yg = fullfile(ws,'ygem912');
restoredefaultpath;
raven = fullfile(ws,'raven_b3');
p = strsplit(genpath(raven), pathsep);
p = p(~contains(p,[filesep '.git']) & ~cellfun(@isempty,p));
addpath(strjoin(p,pathsep));
grb = getenv('GUROBI_MATLAB');  % folder with gurobi.m and the mex files
if isempty(grb), grb = 'C:/gurobi1301/win64/matlab'; end
addpath(grb);
addpath(fullfile(yg,'code')); addpath(fullfile(yg,'code','otherChanges'));
addpath(fullfile(ws,'gpd'));
setRavenSolver('gurobi');
end

function fd = getTmazeDataPath(cfg_in)
% function fd = getTmazeDataPath(cfg_in)
%
% get list of folders with data to analyze
%
% assumes that data is organized as AllDataFolder > RatFolder >
% SessionFolder, i.e. C:\data\R050\R050-2014-04-03 etc..
%
% CONFIGS
%
% cfg_def.rats = {'R042','R044','R050','R064'};
% cfg_def.sessions = {}; exact folder names, e.g. {'R064-2015-04-20'}
%   With sessions, infer rats from the IDs. An explicit cfg.rats limits
%   the search to those rats. An empty cell array keeps all eligible days.
% cfg_def.requireMetadata = 1;
% cfg_def.requireCandidates = 0;
% cfg_def.requireEvents = 0;
% cfg_def.verbose = 1;
% cfg_def.userpath = ''; parent of rat folders, defaults to getBaseFP
%
% OUTPUT
%
% fd: cell array with found data folders
%
% MvdM 2015
% youkitan 2016-11-22 edit: added user input for path

cfg_def.rats = {'R042','R044','R050','R064'};
cfg_def.sessions = {};
cfg_def.requireMetadata = 1;
cfg_def.requireCandidates = 0;
cfg_def.requireEvents = 0;
cfg_def.verbose = 1;
cfg_def.userpath = '';

mfun = mfilename;
cfg = ProcessConfig(cfg_def,cfg_in,mfun);

% A session ID already identifies its rat, e.g. R064-2015-04-20.
if ~iscellstr(cfg.sessions)
    error('getTmazeDataPath:InvalidSessions','Supply session IDs in a cell array.')
end
if ~isempty(cfg.sessions)
    valid = regexp(cfg.sessions(:),'^R[0-9]{3}-[^/\\]+$','once');
    if any(cellfun(@isempty,valid))
        error('getTmazeDataPath:InvalidSessions','Use session IDs such as R064-2015-04-20.')
    end
    rats = unique(strtok(cfg.sessions(:),'-'),'stable');
    if isfield(cfg_in,'rats')
        rats = intersect(rats,cfg.rats,'stable');
    end
    cfg.rats = rats;
end

% Resolve relative roots once, before entering any rat folder.
if isempty(char(cfg.userpath))
    base_fp = getBaseFP;
else
    base_fp = cfg.userpath;
end

curr_pwd = pwd;
restoreFolder = onCleanup(@() cd(curr_pwd));
cd(base_fp);
base_fp = pwd;

fd = {};
for iRat = 1:length(cfg.rats)
    ratFolder = fullfile(base_fp,cfg.rats{iRat});
    if ~isempty(cfg.sessions) && ~isfolder(ratFolder)
        continue
    end
    cd(ratFolder);

    temp_fd = dir; 
    temp_fd = temp_fd(3:end); % remove . and ..
    temp_fd = temp_fd([temp_fd.isdir]); % only consider dirs
    if ~isempty(cfg.sessions)
        temp_fd = temp_fd(ismember({temp_fd.name},cfg.sessions));
    end
    
    for iFD = 1:length(temp_fd)
        
        cd(temp_fd(iFD).name);
        
        if cfg.requireMetadata
           m = FindFiles('*metadata.mat');
           if isempty(m)
               cd ..
               continue;
           end
        end
        
        if cfg.requireCandidates
           m = FindFiles('*candidates.mat');
           if isempty(m)
               cd ..
               continue;
           end
        end
        
        if cfg.requireEvents
            m = FindFiles('*.nev');
           if isempty(m)
               cd ..
               continue;
           end
        end
        
        % accept
        fd = cat(1,fd,pwd);
        
        cd .. % return to rat folder
        
    end % of session folders
    
end

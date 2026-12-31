function libis_dispatch(temporary)
% LIBIS_DISPATCH Consume LIBIS_REQUEST and optionally remove the worker path on exit.
if nargin && temporary
    folder=getenv('LIBIS_WORKER');
    cleanup=onCleanup(@() rmpath(folder));
end
% Read data separately from the fixed command line.
cfg=jsondecode(getenv('LIBIS_REQUEST'));
setenv('LIBIS_REQUEST','');
setenv('LIBIS_SKIP_STARTUP','');
try
    folder=fileparts(mfilename('fullpath'));
    assert(strcmp(folder,getenv('LIBIS_WORKER')),'Unexpected libis_dispatch.');
    if any(strcmp(cfg.operation,{'copy','start','verify'}))
        assert(strcmp(which('libis_activate'),fullfile(folder,'libis_activate.m')), ...
            'Unexpected libis_activate.');
    end
    info=dispatch(cfg);
catch err
    respond(cfg,struct('failure',err.message));
    rethrow(err)
end
respond(cfg,info);
end

function info=dispatch(cfg)
% Run one worker operation and report the initial environment and requested status.
assert(usejava('jvm'),'Enable the JVM.');
info=struct('release',version('-release'),'arch',computer('arch'),'extension',mexext);
info.userpath=userpath;
info.startups=which('startup','-all');
info.gateway=which('multi_mex');
info.setup=which('libis_setup');
info.multi=which('multi');
interactive=isfield(cfg,'interactive') && cfg.interactive;
if any(strcmp(cfg.operation,{'check','build'}))
    assert(~isempty(regexp(info.release,'^20[0-9]{2}[ab]$','once')),'Cannot detect MATLAB release.');
    if isempty(cfg.release),cfg.release=['R' info.release];end
end
if ~isempty(cfg.release) && (any(strcmp(cfg.operation,{'check','build'})) || ...
        (isfield(cfg,'checkRelease') && cfg.checkRelease))
    assert(strcmp(cfg.release,['R' info.release]),'Requested MATLAB release does not match the executable.');
end
summary=isfield(cfg,'summary') && cfg.summary;
desktop=isfield(cfg,'desktop') && cfg.desktop;
switch cfg.operation
    case 'probe'
        info.active=isappdata(0,'libisActiveGateway');
    case 'copy'
        libis_activate(cfg.root,true);
        expected=fullfile(cfg.root,'matlab','bin','libis_install.m');
        assert(strcmp(which('libis_install'),expected),'Unexpected libis_install.');
        libis_install(cfg.destination);
    case 'check'
        addpath(fullfile(cfg.root,'matlab','bin'));
        libis_stable(cfg.release);
        libis_build_check(cfg.options,'R2018a');
    case 'build'
        addpath(fullfile(cfg.root,'matlab'));
        assert(strcmp(which('make'),fullfile(cfg.root,'matlab','make.m')),'Unexpected make.');
        make('R2018a',cfg.release,cfg.options);
    case {'start','verify'}
        if isfield(cfg.options,'selected')
            assert(isfile(fullfile(userpath,'libis.json')),'Missing userpath/libis.json.');
            if ~interactive
                addpath(cfg.root,'-begin');
            end
            assert(strcmp(which('libis'),fullfile(cfg.root,'libis.m')),'Unexpected libis launcher.');
            % Keep activation warnings out of the summary returned to the caller.
            state=libis('start');
            assert(strcmp(state.state,'active'),'Failed to activate selected runtime.');
            if summary
                info.summary=evalc('libis(''status'');');
                info.active=true;
            else
                disp(state.gateway);
            end
        elseif isfield(cfg.options,'selectionAPI')
            base=fullfile(cfg.root,'matlab','bin');
            addpath(base,'-begin');
            assert(strcmp(which('libis_setup'),fullfile(base,'libis_setup.m')),'Unexpected libis_setup.');
            [file,~]=libis_setup('local',cfg.options.selectionAPI);
            assert(startsWith(file,[fullfile(cfg.root,'build') filesep]),'Unexpected MEX.');
            assert(double(trace(multi([1 2;3 4])))==5,'Unexpected trace.');
        elseif interactive && strcmp(cfg.operation,'start')
            launcher=cfg.root;
            if ~isfile(fullfile(launcher,'libis.m'))
                launcher=fileparts(fileparts(mfilename('fullpath')));
            end
            libis_activate(cfg.root,true,launcher);
        else
            libis_activate(cfg.root,strcmp(cfg.operation,'start'));
        end
    case 'disabled'
        assert(~isappdata(0,'libisActiveGateway'),'Another startup still activates libis.');
    case 'status'
        info.active=isappdata(0,'libisActiveGateway');
        if info.active, libis_check(); end
        if summary
            info.summary=read_status();
        elseif desktop
            disp(info)
        end
    otherwise
        error('Unknown operation')
end
if desktop && summary,fprintf('%s',info.summary);end
end

function text=read_status()
% Use the source launcher for this query only, without changing the user's path.
root=fileparts(fileparts(mfilename('fullpath')));
before=path;
cleanup=onCleanup(@() path(before));
addpath(root,'-begin');
assert(strcmp(which('libis'),fullfile(root,'libis.m')),'Unexpected libis launcher.');
text=evalc('libis(''status'');');
end

function respond(cfg,info)
% When a result path is supplied, move a closed UTF-8 JSON file into place.
if ~isempty(cfg.result)
    temp=[cfg.result '.tmp'];
    fid=fopen(temp,'w','n','UTF-8');
    assert(fid>=0,'Cannot open worker response.');
    closeFile=onCleanup(@() fclose(fid));
    fprintf(fid,'%s',jsonencode(info));
    clear closeFile
    movefile(temp,cfg.result);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

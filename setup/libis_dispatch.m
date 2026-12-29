function libis_dispatch(temporary)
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
assert(usejava('jvm'),'Enable the JVM.');
info=struct('release',version('-release'),'arch',computer('arch'),'extension',mexext);
info.userpath=userpath;
info.startups=which('startup','-all');
info.gateway=which('multi_mex');
info.setup=which('libis_setup');
info.multi=which('multi');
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
        libis_activate(cfg.root,strcmp(cfg.operation,'start'));
    case 'disabled'
        assert(~isappdata(0,'libisActiveGateway'),'Another startup still activates libis.');
    case 'status'
        info.active=isappdata(0,'libisActiveGateway');
        disp(info)
        if info.active, libis_check(); end
    otherwise
        error('Unknown operation')
end
end

function respond(cfg,info)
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

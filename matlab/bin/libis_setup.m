function [file,deps]=libis_setup(target,api)
% LIBIS_SETUP Select a matching packaged MEX, or 'local' for make output.
% No arguments: prefer R2018a, then R2017b. Explicit targets never fall back.
%   file=libis_setup(target,api) returns the selected path. With a target
%   and no api, select R2018a. Failed activation restores the previous path.
%   [file,deps]=libis_setup(target,api) also runs provider diagnostics
%   and returns the result of libis_doctor before completing activation.
base=fileparts(mfilename('fullpath'));
root=fileparts(fileparts(base));
release=['R' version('-release')];
leaf=['multi_mex.' mexext];
platform=fullfile(base,release,mexext);
if nargin==0
    failures={};
    entries=dir(platform);
    names=sort({entries([entries.isdir]).name});
    names=names(~cellfun('isempty',regexp(names,'^[a-zA-Z0-9_-]+$','once')));
    names=unique([{'appleclang','msvc','clang'},names],'stable');
    for choice={'R2018a','R2017b'}
        for k=1:numel(names)
            if ~strcmp(names{k},'local') && isfile(fullfile(platform,names{k},choice{1},leaf))
                try
                    if nargout>1
                        [file,deps]=libis_setup(names{k},choice{1});
                    else
                        file=libis_setup(names{k},choice{1});
                    end
                    return
                catch err
                    if strcmp(err.identifier,'libis:shadow'), rethrow(err); end
                    failures{end+1}=sprintf('%s/%s: %s',names{k},choice{1},err.message);
                    warning('libis:skip','%s',failures{end});
                end
            end
        end
    end
    if ~isempty(failures)
        error('libis:unusable','No usable MEX. %s',strjoin(failures,' | '));
    end
    error('libis:missing','No packaged MEX for %s / %s (%s). Get the full source tree and run make, then libis_setup(''local'').',release,computer('arch'),mexext);
end
if nargin<2, api='R2018a'; end
api=validatestring(api,{'R2017b','R2018a'});
target=char(target);
if isempty(regexp(target,'^[a-zA-Z0-9_-]+$','once'))
    error('libis:target','Invalid library target.');
end
if strcmp(target,'local')
    folder=fullfile(root,'build',['mex-' release '-' mexext '-' api]);
    if isfile(fullfile(folder,'Release',leaf)), folder=fullfile(folder,'Release'); end
else
    folder=fullfile(platform,target,api);
end
file=fullfile(folder,leaf);
if ~isfile(file)
    error('libis:missing','No matching binary at %s. Check the release, CPU and API or build from the full source tree.',file);
end
key='libisActiveGateway';
previous=path;
had=isappdata(0,key);
folders={folder};
if had
    old=getappdata(0,key);
    assert(strcmp(old.base,base),'libis:shadow','Detach the previous installation before switching.');
    folders=unique([old.folders folders]);
end
clear multi_mex
try
    if had && ~strcmp(old.file,file) && any(strcmp(strsplit(path,pathsep),fileparts(old.file)))
        rmpath(fileparts(old.file));
    end
    addpath(fileparts(base),folder,'-begin');
    setappdata(0,key,struct('base',base,'file',file,'folders',{folders}));
    if nargout>1 || (strcmp(target,'local') && isfield(libis_identity(file),'providers'))
        deps=libis_doctor();
    else
        libis_check();
    end
catch err
    clear multi_mex
    path(previous);
    if had
        setappdata(0,key,old);
    elseif isappdata(0,key)
        rmappdata(0,key);
    end
    rethrow(err)
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

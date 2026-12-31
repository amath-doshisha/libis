function libis_activate(root,manual,launcher)
% LIBIS_ACTIVATE Select local R2018a when manual is true, then check the build.
% Otherwise verify the existing selection under root.
base=fullfile(root,'matlab','bin');
% Snapshot before adding bin. libis_setup only protects changes inside its call.
key='libisActiveGateway';
previous=path;
had=isappdata(0,key);
old=getappdata(0,key);
if ~manual && had
    % A numbered startup may have selected a newer sibling since registration.
    [parent,release,suffix]=fileparts(root);
    release=[release suffix];
    [~,container]=fileparts(parent);
    pattern='^(?:0|[1-9][0-9]*)(?:[.](?:0|[1-9][0-9]*)){2}(?:-dev[.][1-9][0-9]*)?$';
    if strcmp(container,'libis') && ~isempty(regexp(release,pattern,'once'))
        selected=fileparts(fileparts(old.base));
        [folder,name,suffix]=fileparts(selected);
        name=[name suffix];
        assert(strcmp(folder,parent) && ~isempty(regexp(name,pattern,'once')), ...
            'libis:shadow','Unexpected libis version directory.');
        root=selected;
        base=fullfile(root,'matlab','bin');
    end
end
if manual
    if had
        assert(strcmp(old.base,base),'libis:shadow', ...
            'Run libis_unsetup before switching installations.');
    end
    assert(isfile(fullfile(base,'libis_setup.m')),'libis:missingSetup', ...
        'Missing libis_setup.m in %s.',base);
    % Capture a handle, so cleanup also works when interrupted during checks.
    state=containers.Map({'pending'},{true});
    guard=onCleanup(@() restore_activation(state,previous,key,had,old));
    addpath(base);
end
assert(strcmp(which('libis_setup'),fullfile(base,'libis_setup.m')),'Unexpected libis_setup.');
assert(strcmp(which('libis_check'),fullfile(base,'libis_check.m')),'Unexpected libis_check.');
assert(strcmp(which('libis_doctor'),fullfile(base,'libis_doctor.m')),'Unexpected libis_doctor.');
if manual
    [file,~]=libis_setup('local','R2018a');
else
    libis_doctor();
    file=which('multi_mex');
end
assert(startsWith(file,[fullfile(root,'build') filesep]),'Unexpected gateway.');
assert(double(trace(multi([1 2;3 4])))==5,'Unexpected trace.');
disp('libis trace OK (5)')
% Hold an interactive launcher across cd, inside the activation rollback guard.
if manual && nargin==3
    assert(isfile(fullfile(launcher,'libis.m')),'libis:missingLauncher','Missing libis launcher.');
    active=getappdata(0,key);
    active.priorPath=previous;
    if had && isfield(old,'priorPath'),active.priorPath=old.priorPath;end
    if ~any(strcmp(strsplit(path,pathsep),launcher))
        addpath(launcher,'-begin');
        active.launcher=launcher;
        active.folders{end+1}=launcher;
    end
    setappdata(0,key,active);
end
if manual, remove(state,'pending'); end
end

function restore_activation(state,previous,key,had,old)
% Restore the path and selection only while manual activation is pending.
if ~isKey(state,'pending'), return, end
% Release a newly selected binary before restoring the previous search order.
if isappdata(0,key)
    current=getappdata(0,key);
    if ~had || ~isequal(current,old)
        clear multi_mex
    end
end
path(previous);
if had
    setappdata(0,key,old);
elseif isappdata(0,key)
    rmappdata(0,key);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

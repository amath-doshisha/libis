function libis_activate(root,manual)
base=fullfile(root,'matlab','bin');
% Snapshot before adding bin. libis_setup only protects changes inside its call.
key='libisActiveGateway';
previous=path;
had=isappdata(0,key);
old=getappdata(0,key);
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
if manual
    libis_setup('local','R2018a');
end
assert(strcmp(which('libis_check'),fullfile(base,'libis_check.m')),'Unexpected libis_check.');
file=libis_check();
assert(startsWith(file,[fullfile(root,'build') filesep]),'Unexpected gateway.');
assert(strcmp(which('libis_doctor'),fullfile(base,'libis_doctor.m')),'Unexpected libis_doctor.');
libis_doctor
assert(double(trace(multi([1 2;3 4])))==5,'Unexpected trace.');
disp('libis trace OK (5)')
if manual, remove(state,'pending'); end
end

function restore_activation(state,previous,key,had,old)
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

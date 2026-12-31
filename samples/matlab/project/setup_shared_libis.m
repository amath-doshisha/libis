function setup_shared_libis(root,local)
% SETUP_SHARED_LIBIS Activate the current machine's approved shared or local libis.
%   setup_shared_libis uses the local libis-R<release>-<mexext>.mat beside this
%   file, or fullfile(prefdir,'libis-v1.mat') when the first file is absent.
%   setup_shared_libis(profileFile) selects an explicit trusted local profile.
%   setup_shared_libis(root,true) selects a local R2018a build as before.
%   setup_shared_libis(root,false) selects a packaged gateway as before.
%   Use libis_shared('stop') before changing a shared installation.
before=path;
try
    if nargin<2
        here=fileparts(mfilename('fullpath'));
        if nargin==0
            root=fullfile(here,['libis-R' version('-release') '-' mexext '.mat']);
            if ~isfile(root),root=fullfile(prefdir,'libis-v1.mat');end
        end
        assert(isfile(root),'libis:profile','Missing local profile for %s: %s',mexext,root);
        helper=here;
        if ~isfile(fullfile(helper,'libis_shared.m'))
            helper=fullfile(fileparts(fileparts(fileparts(here))),'setup');
        end
        assert(isfile(fullfile(helper,'libis_shared.m')),'libis:missingSetup','Missing local libis_shared.m.');
        addpath(helper,'-begin');
        assert(strcmp(which('libis_shared'),fullfile(helper,'libis_shared.m')),'libis:shadow','Conflicting launcher.');
        libis_shared('start',root);
    else
        addpath(fullfile(root,'matlab','bin'))
        assert(strcmp(which('libis_setup'),fullfile(root,'matlab','bin','libis_setup.m')))
        if local
            libis_setup('local','R2018a');
        else
            libis_setup;
        end
        libis_check;
    end
catch err
    path(before);
    rethrow(err)
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

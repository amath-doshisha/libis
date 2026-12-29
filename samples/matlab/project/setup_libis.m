function setup_libis(root,local)
addpath(fullfile(root,'matlab','bin'))
assert(strcmp(which('libis_setup'),fullfile(root,'matlab','bin','libis_setup.m')))
if local
    libis_setup('local','R2018a');
else
    libis_setup;
end
libis_check;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

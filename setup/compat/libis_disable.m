function libis_disable(varargin)
% Compatibility wrapper for libis('disable',...).
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
assert(strcmp(which('libis'),fullfile(root,'libis.m')), ...
    'Select the matching libis source root and check which libis -all.');
libis('disable',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

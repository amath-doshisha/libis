function libis_uninstall(varargin)
% Compatibility wrapper for libis('uninstall',...).
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
assert(strcmp(which('libis'),fullfile(root,'libis.m')), ...
    'Select the matching libis source root and check which libis -all.');
% Only a legacy empty text destination is treated as omitted.
if nargin==2 && ((ischar(varargin{end}) && isequal(varargin{end},'')) || ...
        (isstring(varargin{end}) && isequal(varargin{end},"")))
    varargin(end)=[];
end
libis('uninstall',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

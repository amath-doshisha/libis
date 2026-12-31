function info=update_libis(varargin)
% UPDATE_LIBIS Prepare a named draft without changing the default.
%   update_libis('Source',src,'Work','1.2.0-dev.1','Action','plan')
%   Specify Root and LocalDir for a non-default installation. Changes go
%   to root/1.2.0-dev.1. Use Required to list all required build keys.
%   Resuming requires Expected equal to the previous draft hash.
%   Action plan reports input changes in info.targets when registered.
%   The result is pending until reviewed and promoted.
%   Use 'Action','apply' to execute a reviewed plan in batch mode.
%   See also libis, libis_shared.
info=libis_manage('update',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

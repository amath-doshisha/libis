function info=uninstall_libis(varargin)
% UNINSTALL_LIBIS Detach only this local registration. Keep shared data.
%   uninstall_libis('LocalDir',folder,'Action','plan')
%   LocalDir selects one release and architecture on this machine.
%   Stop all active sessions first. Startup edits are removed only when
%   unchanged. The disabled profile, drafts, launchers, backups, shared
%   versions and external dependencies are retained.
%   Use 'Action','apply' to execute a reviewed plan in batch mode.
%   See also libis, libis_shared.
info=libis_manage('uninstall',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

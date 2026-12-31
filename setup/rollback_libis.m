function info=rollback_libis(varargin)
% ROLLBACK_LIBIS Restore a local snapshot or a shared release.
%   rollback_libis('Backup',id,'Scope','local','Action','plan')
%   Backup is the ID returned by promotion. Scope local activates a
%   private snapshot. Scope shared replaces the normal release only,
%   requires Expected, and retains drafts. Review other devices afterwards.
%   Select Root and LocalDir explicitly when working with several roots.
%   Use 'Action','apply' to execute a reviewed plan in batch mode.
%   See also libis, libis_shared.
info=libis_manage('rollback',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

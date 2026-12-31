function info=promote_libis(varargin)
% PROMOTE_LIBIS Deploy an accepted draft and retain the previous release.
%   promote_libis('next','Expected',hash,'Action','plan')
%   Use Root and LocalDir to select the installation. Work is required.
%   Evidence is an independent local JSON file containing releaseHash,
%   approved and results (key, record and stages for every build).
%   Review all 17 stages before approval. Keep info.backup for recovery.
%   After promotion verify peers separately. It never edits their settings.
%   Use 'Action','apply' to execute a reviewed plan in batch mode.
%   See also libis, libis_shared.
info=libis_manage('promote',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

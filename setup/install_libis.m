function info=install_libis(varargin)
% INSTALL_LIBIS Choose an installation folder or attach a trusted profile.
%   install_libis(root,'Mode','new','Source',src,'Action','plan')
%   Root is the parent of 1.1.0/. Omit it in the desktop to choose a folder.
%   Mode new builds a pending draft. Use Source, Work and LocalDir to set
%   the complete checkout, draft name and private launcher folder.
%   Mode migrate takes a trusted legacy Profile. Mode attach accepts an
%   approved Profile for an existing installation. To rebind local pins
%   after a multi-platform release, also supply its reviewed Expected hash.
%   Mode rebuild requires Expected. Set Target, API and UseActive=true
%   to package the active tested gateway, which is detached on return.
%   StartupFile edits require Startup manual, auto or direct. Default none.
%   Manual adds LocalDir to the path. Auto and direct also start the
%   approved profile unless LIBIS_SKIP_STARTUP is 1. These shared startup
%   blocks are independent of the numbered copy's prop.json switch.
%   Use 'Action','apply' to execute a reviewed plan in batch mode.
%   See also libis, libis_shared.
info=libis_manage('install',varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function libis_stable(expected)
% LIBIS_STABLE Compare MATLAB to the stable release confirmed by the operator.
if nargin==0 || isempty(expected), expected=getenv('LIBIS_MATLAB_STABLE'); end
assert(~isempty(regexp(char(expected),'^R[0-9]{4}[ab]$','once')) && ...
    strcmp(expected,['R' version('-release')]) && ~contains(lower(version),'prerelease'), ...
    'libis:release','Confirm the latest stable MATLAB release, set LIBIS_MATLAB_STABLE and launch that version.');
fprintf('%s | %s | %s | %s\n',char(datetime('now')),version,computer('arch'),mexext);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

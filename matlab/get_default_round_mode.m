function mode=get_default_round_mode()
% GET_DEFAULT_ROUND_MODE  Return the current setting (default 0).
%   The result is -1, 0 or 1.
global default_round_mode
if isempty(default_round_mode), default_round_mode=0; end
validateattributes(default_round_mode,{'double'},{'real','scalar','finite'});
mode=default_round_mode;
assert(mode==0 || mode==-1 || mode==1,'libis:multi:round','Invalid mode.');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

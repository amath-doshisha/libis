function set_default_round_mode(mode)
% SET_DEFAULT_ROUND_MODE  Set default_round_mode after validation. Omit the input to reset.
%   A finite real numeric scalar is reduced to its sign (-1, 0 or 1). Reset selects 0.
global default_round_mode
if nargin==0, mode=0; end
validateattributes(mode,{'numeric'},{'real','scalar','finite'});
default_round_mode=sign(double(mode));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

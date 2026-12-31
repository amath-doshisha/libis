function auto_prec_enabled()
% AUTO_PREC_ENABLED  Set the legacy flag without changing stored precision.
%   The flag returned by get_auto_prec_mode becomes true.
%   This compatibility flag does not select arithmetic precision.
global auto_prec_mode
auto_prec_mode=true;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

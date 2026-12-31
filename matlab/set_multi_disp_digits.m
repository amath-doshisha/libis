function set_multi_disp_digits(digits)
% SET_MULTI_DISP_DIGITS  Set legacy display digits independently. Default 15.
%   Display uses get_format_digits, independently of this legacy setting.
global multi_disp_digits
if nargin==0, digits=15; end
validateattributes(digits,{'double'},{'scalar','integer','nonnegative','finite'});
multi_disp_digits=digits;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

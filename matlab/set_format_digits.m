function set_format_digits(digits)
% SET_FORMAT_DIGITS  Set display digits. Zero or no input restores automatic display.
global format_digits
if nargin==0, digits=0; end
validateattributes(digits,{'double'},{'scalar','integer','nonnegative','<=',double(intmax('int32'))});
format_digits=digits;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

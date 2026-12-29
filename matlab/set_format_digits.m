function set_format_digits(digits)
global format_digits;
if exist('format_digits','var')==0 || length(format_digits)~=1
    format_digits=0;
end
if nargin<=0 || digits<=0
    digits=0;
end
format_digits=digits;

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

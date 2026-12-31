function digits=get_format_digits()
% GET_FORMAT_DIGITS  Read display digits. Zero selects automatic formatting.
global format_digits;
if exist('format_digits','var')==0 || length(format_digits)~=1
    format_digits=0;
end
digits=format_digits;

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

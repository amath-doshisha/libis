function digits=get_multi_disp_digits()
% GET_MULTI_DISP_DIGITS  Read the legacy display setting (default 15).
%   Display uses get_format_digits, independently of this legacy setting.
global multi_disp_digits;
if exist('multi_disp_digits','var')==0 || length(multi_disp_digits)~=1
    multi_disp_digits=15;
end
digits=multi_disp_digits;

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

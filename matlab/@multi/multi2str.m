function s=multi2str(A,opt)
% MULTI2STR  Format with an optional digit count or format specification.
if nargin<2, s=num2str(A); else, s=num2str(A,opt); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

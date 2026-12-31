function z=eq(x,y)
% EQ  Apply eq after promotion and singleton expansion.
%   Intervals are equal when both endpoints match.
z=multi.binary('eq',x,y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

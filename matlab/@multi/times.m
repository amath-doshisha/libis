function z=times(x,y)
% TIMES  Apply times after promotion and singleton expansion.
%   A d or z result requires nearest rounding. Interval results must be finite.
z=multi.binary('times',x,y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

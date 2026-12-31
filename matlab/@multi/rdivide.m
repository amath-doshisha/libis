function z=rdivide(x,y)
% RDIVIDE  Apply rdivide after promotion and singleton expansion.
%   A d or z result requires nearest rounding. Interval results must be finite.
%   An interval divisor must exclude zero.
z=multi.binary('rdivide',x,y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

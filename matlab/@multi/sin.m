function y=sin(x)
% SIN  Elementwise sin. Interval results enclose the range.
%   d and z require nearest rounding.
y=multi.elementaryValue('sin',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

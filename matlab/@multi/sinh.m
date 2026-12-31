function y=sinh(x)
% SINH  Elementwise sinh. Interval results enclose the range.
%   d and z require nearest rounding.
y=multi.elementaryValue('sinh',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

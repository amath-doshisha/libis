function y=cosh(x)
% COSH  Elementwise cosh. Interval results enclose the range.
%   d and z require nearest rounding.
y=multi.elementaryValue('cosh',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

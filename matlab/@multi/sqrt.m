function y=sqrt(x)
% SQRT  Elementwise sqrt. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('sqrt',x,false);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

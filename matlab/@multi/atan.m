function y=atan(x)
% ATAN  Elementwise atan. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('atan',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

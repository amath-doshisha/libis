function y=log2(x)
% LOG2  Elementwise log2. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('log2',x,false);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

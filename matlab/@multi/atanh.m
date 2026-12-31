function y=atanh(x)
% ATANH  Elementwise atanh. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('atanh',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

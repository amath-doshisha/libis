function y=tanh(x)
% TANH  Elementwise tanh. Interval results enclose the range.
%   d and z require nearest rounding.
y=multi.elementaryValue('tanh',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

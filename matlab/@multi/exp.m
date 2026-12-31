function y=exp(x)
% EXP  Elementwise exp. Interval results enclose the range.
%   d and z require nearest rounding.
y=multi.elementaryValue('exp',x,false);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

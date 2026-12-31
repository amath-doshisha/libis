function y=acos(x)
% ACOS  Elementwise acos. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('acos',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

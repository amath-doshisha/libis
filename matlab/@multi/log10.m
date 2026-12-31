function y=log10(x)
% LOG10  Elementwise log10. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('log10',x,false);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

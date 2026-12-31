function y=acosh(x)
% ACOSH  Elementwise acosh. Interval results enclose the principal values.
%   d and z require nearest rounding.
y=multi.elementaryValue('acosh',x,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

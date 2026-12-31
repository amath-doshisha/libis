function y=isnan(x)
% ISNAN  Test each element and return a logical array of the same shape.
%   Either interval endpoint can trigger the NaN test.
y=multi.predicate('isnan',x);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

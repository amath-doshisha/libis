function y=isinf(x)
% ISINF  Test each element and return a logical array of the same shape.
%   Either interval endpoint can trigger the infinity test.
y=multi.predicate('isinf',x);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

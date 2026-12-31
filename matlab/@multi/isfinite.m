function y=isfinite(x)
% ISFINITE  Test each element and return a logical array of the same shape.
%   Both interval endpoints must be finite.
y=multi.predicate('isfinite',x);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

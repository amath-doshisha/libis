function z=or(x,y)
% OR  Elementwise logical result.
%   Either operand raises an error if an interval contains zero and nonzero values.
%   Incompatible or oversized output shapes are rejected before truth tests.
multi.binaryShape(x,y);
z=multi.truth(x) | multi.truth(y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

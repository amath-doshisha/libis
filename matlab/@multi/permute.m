function y=permute(x,order)
% PERMUTE  Reorder the dimensions according to order.
%   The stored type and precision are preserved.
y=multi.transformed(x,permute(x.data,order));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

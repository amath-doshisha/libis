function y=ipermute(x,order)
% IPERMUTE  Undo a dimension permutation given the original order.
%   The stored type and precision are preserved.
y=multi.transformed(x,ipermute(x.data,order));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

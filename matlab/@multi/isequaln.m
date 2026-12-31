function y=isequaln(x,b,varargin)
% ISEQUALN  Compare shapes and values of multi and full double arrays.
%   No expansion. Compare interval endpoints and ignore precision metadata.
%   Matching NaN components are equal.
y=multi.sameValues(true,x,b,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

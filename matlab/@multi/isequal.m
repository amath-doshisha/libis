function y=isequal(x,b,varargin)
% ISEQUAL  Compare shapes and values of multi and full double arrays.
%   No expansion. Compare interval endpoints and ignore precision metadata.
%   Matching NaN components are unequal.
y=multi.sameValues(false,x,b,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function z=mrdivide(x,y)
% MRDIVIDE  Solve z*y=x by nonconjugate transposition.
%   A scalar y uses elementwise right division.
if isscalar(y), z=x./y; else, z=transpose(mldivide(transpose(y),transpose(x))); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

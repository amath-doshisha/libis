function y=pagetranspose(x)
% PAGETRANSPOSE  Transpose the first two axes of each page without conjugation.
y=permute(x,[2 1 3:ndims(x)]);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

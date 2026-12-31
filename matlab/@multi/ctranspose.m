function y=ctranspose(x)
% CTRANSPOSE  Transpose and apply conjugation exactly once.
if isa(x.data,'double')
    y=multi.nativeResult(x,x.data',storageType(x));
else
    y=conj(transpose(x));
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

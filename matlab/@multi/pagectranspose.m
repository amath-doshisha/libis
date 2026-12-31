function y=pagectranspose(x)
% PAGECTRANSPOSE  Conjugate and transpose the first two axes of each page.
if isa(x.data,'double')
    y=multi.nativeResult(x,conj(permute(x.data,[2 1 3:ndims(x.data)])),storageType(x));
else
    y=conj(pagetranspose(x));
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function i=index_to_ith(I,dim)
% INDEX_TO_ITH  Return a one-based linear index from column-major subscripts.
[dim,LD]=multi.indexLayout(dim);
validateattributes(I,{'double'},{'vector','integer','positive','numel',numel(dim)});
if any(I(:).'>dim), error('libis:multi:index','Index exceeds dimensions.'); end
ndim=length(dim);
i=I(1);
k=2;
while k<=ndim
    i=i+(I(k)-1)*LD(k-1);
    k=k+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

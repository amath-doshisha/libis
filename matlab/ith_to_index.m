function I=ith_to_index(i,dim)
% ITH_TO_INDEX  Return column-major subscripts for a one-based linear index.
[dim,LD]=multi.indexLayout(dim);
validateattributes(i,{'double'},{'scalar','integer','positive','<=',LD(end)});
ndim=length(dim);
I=zeros(1,ndim);
k=ndim;
while k>=2
    I(k)=floor((i-1)/LD(k-1))+1;
    i=mod(i-1,LD(k-1))+1;
    k=k-1;
end
I(1)=i;

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

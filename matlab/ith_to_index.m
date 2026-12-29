function I=ith_to_index(i,dim)
ndim=length(dim);
LD=dim;
k=2;
while k<=ndim
    LD(k)=LD(k)*LD(k-1);
    k=k+1;
end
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

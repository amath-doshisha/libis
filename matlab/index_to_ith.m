function i=index_to_ith(I,dim)
ndim=length(dim);
LD=dim;
k=2;
while k<=ndim
    LD(k)=LD(k)*LD(k-1);
    k=k+1;
end
i=I(1);
k=2;
while k<=ndim
    i=i+(I(k)-1)*LD(k-1);
    k=k+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

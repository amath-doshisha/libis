function [value,dim0,dim1,dim2]=query_compatible_dims(dim1,dim2)
n1=length(dim1);
n2=length(dim2);
n0=max(n1,n2);
dim0=[];
value=true;
i=1;
while value==true && i<=n0
    if i>n1
        dim1(i)=1;
    end
    if i>n2
        dim2(i)=1;
    end
    if dim1(i)~=dim2(i) && dim1(i)~=1 && dim2(i)~=1
        value=false;
    end
    i=i+1;
end
if value==true
    dim0=max(dim1,dim2);
    i=1;
    while i<=n0
        if dim1(i)==0 || dim2(i)==0
            dim0(i)=0;
        end
        i=i+1;
    end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function [value,dim0,dim1,dim2]=query_compatible_dims(dim1,dim2)
% QUERY_COMPATIBLE_DIMS  Expand singleton dimensions, preserving zeros.
%   [ok,out,a,b]=query_compatible_dims(a,b) pads both shapes with ones.
%   Incompatible dimensions give false and an empty output shape.
validateattributes(dim1,{'double'},{'vector','nonnegative','integer','finite'});
validateattributes(dim2,{'double'},{'vector','nonnegative','integer','finite'});
dim1=dim1(:).';
dim2=dim2(:).';
multi.checkShape(dim1);
multi.checkShape(dim2);
n=max(numel(dim1),numel(dim2));
dim1(end+1:n)=1;
dim2(end+1:n)=1;
value=all(dim1==dim2 | dim1==1 | dim2==1);
dim0=[];
if value
    dim0=dim1;
    dim0(dim1==1)=dim2(dim1==1);
    multi.checkShape(dim0);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function [b,idx]=sort(x,varargin)
% SORT  Stably sort multi values along one dimension.
%   B = sort(A) sorts along the first nonsingleton dimension.
%   [B,I] = sort(A,dim,direction) returns one-based double indices
%   within each slice. Use 'ascend' (default) or 'descend'. Either
%   positional argument can be omitted.
%   'MissingPlacement' is 'auto', 'first' or 'last'. Auto puts NaNs
%   last in ascending order and first in descending order.
%   'ComparisonMethod' is 'auto', 'real' or 'abs'. Point values use
%   real then imaginary parts, or magnitude then phase. Auto selects
%   magnitude for complex storage. Multiprecision magnitude and phase
%   are computed at working precision, without conversion to double.
%   R and C use lexicographic endpoint order (real lower, real upper,
%   then imaginary lower and upper for C). This orders whole intervals,
%   not their possible values. 'abs' is unsupported for intervals.
%   Example: [b,i] = sort(multi([3 1 3]),'descend') gives i = [1 3 2].
t=get_type(x);
if any(t=='dz')
    if nargout<2
        raw=sort(x.data,varargin{:});
    else
        [raw,idx]=sort(x.data,varargin{:});
    end
    b=multi.transformed(x,raw);
    return
end
sz=size(x);
dim=find(sz~=1,1);
if isempty(dim), dim=1; end
if ~isempty(varargin) && isnumeric(varargin{1})
    dim=varargin{1};varargin(1)=[];
    validateattributes(dim,{'numeric'},{'scalar','real','finite','positive','integer'});
    dim=double(dim);
end
direction='ascend'; placement='auto'; method='auto';
if mod(numel(varargin),2)
    direction=validatestring(varargin{1},{'ascend','descend'});
    varargin(1)=[];
end
for k=1:2:numel(varargin)
    option=validatestring(varargin{k},{'MissingPlacement','ComparisonMethod'});
    if strcmp(option,'MissingPlacement')
        placement=validatestring(varargin{k+1},{'auto','first','last'});
    else
        method=validatestring(varargin{k+1},{'auto','real','abs'});
    end
end
if any(t=='RC') && strcmp(method,'abs')
    error('libis:multi:unsupported','Interval sorting requires endpoint order.');
end
if isempty(x) || dim>numel(sz) || sz(dim)==1
    b=x;
    if nargout>1, idx=ones(sz); end
    return
end
desc=strcmp(direction,'descend');
first=strcmp(placement,'first') || (strcmp(placement,'auto') && desc);
polar=strcmp(method,'abs') || (t=='c' && strcmp(method,'auto'));
n=sz(dim);
stride=prod(sz(1:dim-1));
defaultPrec=get_default_prec(); precision=defaultPrec;
if polar, precision=bits(x); end
% Compare borrowed components in C. Gather the original records unchanged.
idx=multi_mex('sort_index',precision,double(get_default_round_mode()), ...
    x.data,dim,double(desc),double(first),double(polar),defaultPrec);
if stride==1
    p=reshape(idx,n,[])+(0:n:numel(x)-1);
else
    base=reshape(1:numel(x),sz);
    p=base+(idx-reshape(1:n,[ones(1,dim-1) n 1])).*stride;
end
b=multi.transformed(x,reshape(x.data(p(:)),sz));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

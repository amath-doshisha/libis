function b=sum(x,varargin)
% SUM  Sum over dimensions, keeping the input type for empty sums.
%   sum(x)   sum(x,dims)   sum(x,'all')
[s,dims,t]=multi.reductionSpec(x,varargin{:});
b=x;
if isempty(dims), return; end
if any(t=='dz')
    multi.requireNearest();
    b=multi.nativeResult(x,sum(x.data,dims),t);
    return
end
b=multi.sumAlong(x,s,dims,t);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

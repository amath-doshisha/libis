function y=mean(x,varargin)
% MEAN  Arithmetic mean over the default dimension, dims or 'all'.
%   Empty groups give NaN for points and a domain error for intervals.
%   If both reduced and unreduced axes are empty there are no groups. The result
%   remains empty with its original type and precision.
[s,dims,t]=multi.reductionSpec(x,varargin{:});
y=x;
if isempty(dims), return; end
if any(t=='dz')
    multi.requireNearest();
    y=multi.nativeResult(x,mean(x.data,dims),t);
    return
end
n=prod(s(dims));
if n==0
    s(dims)=1;
    if any(s==0)
        y=multi.zeros(s,'like',x);
    elseif any(t=='RC')
        error('libis:multi:domain','An empty interval mean is undefined.');
    else
        y=multi.nan(s,'like',x);
    end
else
    y=multi.sumAlong(x,s,dims,t)./n;
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

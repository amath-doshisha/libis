function y=prod(x,varargin)
% PROD  Product along the default dimension, dims or 'all'.
%   Empty products use the multiplicative identity of the input type.
[s,dims,t]=multi.reductionSpec(x,varargin{:});
y=x;
if isempty(dims), return; end
if any(t=='dz')
    multi.requireNearest();
    y=multi.nativeResult(x,prod(x.data,dims),t);
    return
end
p=max(bits(x),get_default_prec());
checked=false;
for d=dims
    n=s(d);
    if n==1, continue; end
    stride=prod(s(1:d-1));
    s(d)=1;
    groups=prod(s);
    % Pack complete columns only.
    if n>1 && groups>0 && n<=8192
        batch=min(groups,floor(8192/n));
        rnd=get_default_round_mode();
        for first=0:batch:groups-1
            k=first:min(first+batch-1,groups-1);
            if stride==1 && batch==groups
                cols=reshape(y.data,n,[]);
            else
                idx=multi.axisIndices(k,stride,n);
                cols=reshape(y.data(idx(:)),n,[]);
            end
            values=multi_mex('prod_axis',p,rnd,cols,1);
            if batch==groups
                raw=values;
            else
                if first==0, raw=values; raw(groups)=values(end); end
                raw(k+1)=values;
            end
        end
        y.data=reshape(raw,s);
        y.emptyPrecision=p;
        multi.checkFiniteInterval(y,t);
        checked=true;
        continue
    end
    if n==0 || groups==0
        y=multi.ones(s,'Type',t,'Precision',p);
        checked=false;
        continue
    end
    % Carry the rounded accumulator across blocks without regrouping factors.
    rnd=get_default_round_mode();
    for k=0:groups-1
        start=1+mod(k,stride)+floor(k/stride)*(stride*n);
        for first=0:8192:n-1
            idx=start+(first:min(first+8191,n-1))*stride;
            cols=reshape(y.data(idx),[],1);
            if first==0
                value=multi_mex('prod_axis',p,rnd,cols,1);
            else
                value=multi_mex('prod_axis',p,rnd,cols,1,value);
            end
            if any(t=='RC')
                part=y;
                part.data=value;
                multi.checkFiniteInterval(part,t);
            end
        end
        if k==0, raw=value; raw(groups)=value; end
        raw(k+1)=value;
    end
    y.data=reshape(raw,s);
    y.emptyPrecision=p;
    checked=true;
end
if ~checked, multi.checkFiniteInterval(y,t); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

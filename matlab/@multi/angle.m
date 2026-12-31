function y=angle(x)
% ANGLE  Principal angle in radians. Interval results enclose the principal values.
%   d and z require nearest rounding.
t=get_type(x);
if any(t=='dz')
    multi.requireNearest();
    raw=angle(x.data);
    if isa(raw,'double') && ~issparse(raw) && isreal(raw)
        y=multi.nativeResult(x,raw,'d');
    else
        y=multi.from(raw,'d');
    end
elseif any(t=='RC')
    y=intervalImage(x,'angle');
else
    p=max(bits(x),get_default_prec());
    y=x;
    y.data=multi_mex('angle',p,get_default_round_mode(),x.data);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

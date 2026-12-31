function y=abs(x)
% ABS  Apply abs elementwise, preserving the precision family.
%   d,z require nearest rounding. R,C use an interval enclosure.
t=get_type(x);
if any(t=='RC')
    y=enclose(x,'abs');
elseif any(t=='dz')
    multi.requireNearest();
    raw=abs(x.data);
    if isa(raw,'double') && ~issparse(raw) && isreal(raw)
        y=multi.nativeResult(x,raw,'d');
    else
        y=multi.from(raw,'d');
    end
else
    y=x;
    y.data=multi_mex('abs',bits(x),get_default_round_mode(),x.data);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

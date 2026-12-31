function y=inv(x)
% INV  Invert a square matrix. Interval inversion requires a verified solve.
if numel(size(x))~=2 || size(x,1)~=size(x,2)
    error('libis:multi:shape','Expected a square matrix.');
end
t=get_type(x);
if any(t=='dz')
    multi.requireNearest();
    y=multi.from(inv(x.data),t);
elseif any(t=='RC')
    y=mldivide(x,multi.eye(size(x,1),'like',x));
else
    y=x;
    y.data=multi_mex('inv',max(bits(x),get_default_prec()),get_default_round_mode(),x.data);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

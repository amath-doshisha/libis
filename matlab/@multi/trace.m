function y=trace(x)
% TRACE  Sum the main diagonal of a square matrix.
s=size(x);
if numel(s)~=2 || s(1)~=s(2)
    error('libis:trace:shape','Expected a square matrix.');
end
if s(1)==0
    y=multi.zeros(1,'like',x);
elseif isa(x.data,'double')
    % Preserve diag's configuration checks before sum requires nearest.
    v=diag(x.data);
    get_default_prec();
    get_default_round_mode();
    multi.requireNearest();
    y=multi.nativeResult(x,sum(v,1),storageType(x));
else
    y=sum(diag(x));
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

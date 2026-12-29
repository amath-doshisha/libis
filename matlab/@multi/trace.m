function y=trace(x)
% TRACE Sum the main diagonal of a square multi matrix.
s=size(x);
if numel(s)~=2 || s(1)~=s(2)
    error('libis:trace:shape','Expected a square matrix.');
end
if s(1)==0
    y=multi(0);
else
    y=sum(multi(x.data(1:s(1)+1:end)));
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

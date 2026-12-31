function L=sample_bidiag_lower(e)
% SAMPLE_BIDIAG_LOWER  Unit diagonal with e below it.
m=length(e)+1;
if isa(e,'multi')
    L=multi.zeros(m,m,'like',e);
else
    L=zeros(m,m,'like',e);
end
i=1;
while i<=m
    L(i,i)=1;
    i=i+1;
end
i=1;
while i<=m-1
    L(i+1,i)=e(i);
    i=i+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

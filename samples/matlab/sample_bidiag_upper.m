function R=sample_bidiag_upper(q)
% SAMPLE_BIDIAG_UPPER  Diagonal q with ones directly above it.
m=length(q);
if isa(q,'multi')
    R=multi.zeros(m,m,'like',q);
else
    R=zeros(m,m,'like',q);
end
i=1;
while i<=m
    R(i,i)=q(i);
    i=i+1;
end
i=1;
while i<=m-1
    R(i,i+1)=1;
    i=i+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

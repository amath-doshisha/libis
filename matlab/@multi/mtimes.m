function z=mtimes(x,y)
% MTIMES  Scalar scaling or matrix multiplication.
if isscalar(x) || isscalar(y), z=times(x,y); return; end
[a,b,t,p]=multi.align(x,y);
sa=size(a.data); sb=size(b.data);
if numel(sa)>2 || numel(sb)>2 || sa(2)~=sb(1)
    error('libis:multi:shape','Incompatible matrix dimensions.');
end
multi.checkShape([sa(1) sb(2)]);
if any(t=='dz')
    multi.requireNearest();
    z=multi.nativeResult(a,a.data*b.data,t);
elseif any(sa==0) || any(sb==0)
    z=multi.zeros(sa(1),sb(2),'Type',t,'Precision',p);
else
    z=multi.matrixAligned(a,b,p,t);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function y=norm(x,p)
% NORM  Default p is 2. For d,z use MATLAB norm with nearest rounding.
%   For r,c,R,C vectors use positive integer p up to 2^31-1, Inf or 'fro'.
%   For r,c,R,C nonvector matrices specify 1, Inf or 'fro' explicitly.
%   Interval inputs return a real enclosure.
if nargin<2, p=2; end
t=get_type(x);
if any(t=='dz')
    multi.requireNearest();
    raw=norm(x.data,p);
    if isa(raw,'double') && ~issparse(raw) && isreal(raw)
        y=multi.nativeResult(x,raw,'d');
    else
        y=multi.from(raw,'d');
    end
    return
end
s=size(x);
vector=any(s==1);
fro=isequal(p,'fro');
if numel(s)>2 || ~(fro || (isa(p,'double') && isreal(p) && isscalar(p) && ...
        (p==Inf || p==1 || (vector && p>=1 && p<=intmax('int32') && fix(p)==p))))
    error('libis:multi:unsupported','Unsupported norm.');
end
a=abs(x);
if any(s==0)
    y=multi.zeros(1,'like',a);
elseif ~vector && ~fro
    y=max(sum(a,1+(p==Inf)));
elseif isequal(p,Inf)
    y=max(a);
elseif isequal(p,1)
    y=sum(a);
else
    if fro, p=2; end
    if any(t=='RC')
        y=enclose(sum(enclose(a,'pow',p),'all'),'root',p);
    elseif p==2
        y=sqrt(sum(a.*a,'all'));
    else
        y=sum(a.^p,'all').^(multi(1)./p);
    end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

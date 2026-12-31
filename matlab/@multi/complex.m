function z=complex(x,y)
% COMPLEX  Use one value, or two real components of identical shape.
if nargin==1
    z=multi.from(x,get_type(x,'z'));
    return
end
if ~isreal(x) || ~isreal(y) || ~isequal(size(x),size(y))
    error('libis:multi:shape','Expected equally sized real components.');
end
[a,b,t,p]=multi.align(x,y);
if t=='d'
    z=multi.from(complex(a.data,b.data),'z');
else
    z=a;
    z.data=multi_mex('complex',p,get_default_round_mode(),a.data,b.data);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

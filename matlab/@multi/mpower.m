% z=x^y
function z=mpower(x,y)
s=size(x);
if isscalar(x) && isscalar(y)
    z=x.^y;
elseif length(s)==2 && s(1)==s(2) && isscalar(y) && isa(y,'double') && isreal(y) && floor(y)==y
    if ~isa(x,'multi')
        x=multi(x);
    end
    if y==0
        z=eye(s(1),'multi');
        z=multi_cast(z,get_type(x));
    elseif y>0
        z=eye(s(1),'multi');
        z=multi_cast(z,get_type(x));
        i=1;
        while i<=y
            z=z*x;
            i=i+1;
        end
    elseif y<0
        z=eye(s(1),'multi');
        z=multi_cast(z,get_type(x));
        i=1;
        while i<=-y
            z=z*x;
            i=i+1;
        end
        z=inv(z);
    else
        error('z=mpower(x,y): x should be square matrix, y should be integer.');
    end
else
    error('@multi/mpower');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

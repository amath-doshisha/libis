% z=(x~=y)
function z=ne(x,y)
cmd='ne';
if ~isa(x,'multi')
    x=multi(x);
end
if ~isa(y,'multi')
    y=multi(y);
end
if isscalar(x) || isscalar(y)
    % scalar
    z=logical(multi(cmd,x.data,y.data).data);
else
    xdim=size(x);
    ydim=size(y);
    [flag,zdim,xdim,ydim]=query_compatible_dims(xdim,ydim);
    if flag==false
        error(sprintf('Error in %(): Not compatible sizes',cmd));
    end    
    if prod(xdim==ydim)
        % same size
        z=logical(multi(cmd,x.data,y.data).data);
    else
        % compatible size        
        ndim=length(zdim);
        xn=prod(xdim);
        yn=prod(ydim);
        zn=prod(zdim);
        z=zeros(zdim,'int32');
        zi=1;
        while zi<=zn
            zI=ith_to_index(zi,zdim);
            xI=zI;
            yI=zI;
            k=1;
            while k<=ndim
                xI(k)=min(xI(k),xdim(k));
                yI(k)=min(yI(k),ydim(k));
                k=k+1;
            end
            xi=index_to_ith(xI,xdim);
            yi=index_to_ith(yI,ydim);
            z(zi)=multi(cmd,x.data(xi),y.data(yi)).data;
            zi=zi+1;
        end
        z=logical(z);
    end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

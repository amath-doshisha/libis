% z=x+y
function z=plus(x,y)
cmd='plus';
if ~isa(x,'multi')
    x=multi(x);
end
if ~isa(y,'multi')
    y=multi(y);
end
if isscalar(x) || isscalar(y)
    % scalar
    z=multi(cmd,x.data,y.data);
else
    xdim=size(x);
    ydim=size(y);
    [flag,zdim,xdim,ydim]=query_compatible_dims(xdim,ydim);
    if flag==false
        error(sprintf('Error in %s(): Not compatible sizes',cmd));
    end
    if prod(xdim==ydim)
        % same size
        z=multi(cmd,x.data,y.data);
    else
        % compatible size
        ndim=length(zdim);
        xn=prod(xdim);
        yn=prod(ydim);
        zn=prod(zdim);
        z=zeros(zdim,'multi');
        c=get_type(x,y)
        z=multi_cast(z,c);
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
            output=multi(cmd,x.data(xi),y.data(yi));
            c=get_type(c,get_type(output));
            if c~=get_type(output)
                output=multi_cast(output,c);
            end
            if c~=get_type(z)
                z=multi_cast(z,c);
            end
            z.data(zi)=output.data;            
            zi=zi+1;
        end
    end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

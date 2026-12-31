function [V,D]=eig(A)
% EIG  Return eigenvalues or eigenvectors and a diagonal matrix.
%   For interval A, a group enclosure is repeated once per eigenvalue
%   counted with algebraic multiplicity. Two outputs require separated pairs.
t=get_type(A);
if any(t=='dz')
    multi.requireNearest();
    if nargout<2
        V=wrap(eig(A.data),t);
    else
        [v,d]=eig(A.data);
        V=wrap(v,t); D=wrap(d,t);
    end
elseif any(t=='RC')
    if size(A,1)==0 || size(A,1)~=size(A,2) || numel(size(A))~=2
        error('libis:multi:shape','Expected a nonempty square matrix.');
    end
    if nargout<2
        V=clusters(A);
    else
        [V,d]=eig_verify(A);
        D=diag(d);
    end
elseif nargout<2
    V=multi(multi_mex('eig',max(bits(A),get_default_prec()),0,A.data));
else
    [v,d]=multi_mex('eig',max(bits(A),get_default_prec()),0,A.data);
    V=multi(v); D=multi(d);
end
end

function y=wrap(v,t)
if ~isreal(v), t='z'; end
y=multi.from(v,t);
end

function d=clusters(A)
% Bound the Gershgorin discs, then merge intersecting hulls to a fixed point.
n=size(A,1);
d=complex(diag(A));
zero=multi.zeros(1,'like',A);
A.data(1:n+1:end)=zero.data;
r=imulti1(sum(abs(A),2));
pad=imulti(-r,r);
d=d+complex(pad,pad);
lo=imulti0(d); hi=imulti1(d);
L=[real(lo) imag(lo)]; H=[real(hi) imag(hi)];
count=ones(n,1);
i=1;
while i<=n
    if count(i)==0, i=i+1; continue; end
    j=i+1;
    while j<=n
        if count(j)>0
            a=L; a.data=L.data(i,:); b=H; b.data=H.data(i,:);
            c=L; c.data=L.data(j,:); e=H; e.data=H.data(j,:);
            if ~any(b<c | e<a,'all')
                u=min(a,c); v=max(b,e);
                L.data(i,:)=u.data; H.data(i,:)=v.data;
                count(i)=count(i)+count(j); count(j)=0;
                i=0;
                break
            end
        end
        j=j+1;
    end
    i=i+1;
end
idx=repelem((1:n)',count);
x=L; y=H;
x.data=L.data(idx,1); y.data=H.data(idx,1); re=imulti(x,y);
x.data=L.data(idx,2); y.data=H.data(idx,2); im=imulti(x,y);
d=complex(re,im);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

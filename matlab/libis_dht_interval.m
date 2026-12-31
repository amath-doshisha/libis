function [A,L,U,q,e]=libis_dht_interval(N,M,lambda,c)
% LIBIS_DHT_INTERVAL  Enclose the weighted dhToda recurrence and factors.
%   Inputs must be strictly positive, with disjoint ascending real nodes.
%   Unused entries of the auxiliary tables are zero padding.
validateattributes(N,{'double'},{'real','scalar','positive','integer','finite'});
validateattributes(M,{'double'},{'real','scalar','positive','integer','finite'});
m=numel(lambda);
if ~m || m~=numel(c) || numel(size(lambda))~=2 || numel(size(c))~=2 || ...
        ~any(size(lambda)==1) || ~any(size(c)==1)
    error('libis:multi:shape','Expected nonempty vectors of equal length.');
end
if ~isreal(lambda) || ~isreal(c)
    error('libis:multi:unsupported','Expected real data.');
end
nmax=(N+M)*(m-1)+M*N;
if max([m*(nmax+1),m*m*(M*(N-1)+1),m*m*(N*(M-1)+1)])>double(intmax('int32'))
    error('libis:multi:range','Factor arrays are too large.');
end
[l,w,~,p]=multi.align(lambda,c);
l=multi.from(l(:).','R','Precision',p);
w=multi.from(w(:).','R','Precision',p);
if ~all(l>0) || ~all(w>0) || ~all(l(1:end-1)<l(2:end))
    error('libis:multi:domain','Expected positive weights and separated positive nodes.');
end
if m==1 && nargout==1, A=l; return; end
[A,L,U,q,e]=cover(N,M,l,w,nmax,4);
end

function varargout=cover(N,M,l,w,nmax,depth)
try
    [varargout{1:5}]=factors(N,M,l,w,nmax);
catch err
    if depth==0 || ~strcmp(err.identifier,'libis:multi:unverified'),rethrow(err);end
    box=[l w]; m=numel(l);
    width=imulti1(box)-imulti0(box);
    j=1;
    for i=2:numel(box)
        if width(i)>width(j),j=i;end
    end
    mid=imulti_mid(box(j));lo=imulti0(box(j));hi=imulti1(box(j));
    if ~(lo<mid && mid<hi),rethrow(err);end
    box(j)=imulti(lo,mid);
    [a{1:5}]=cover(N,M,box(1:m),box(m+1:end),nmax,depth-1);
    box(j)=imulti(mid,hi);
    [b{1:5}]=cover(N,M,box(1:m),box(m+1:end),nmax,depth-1);
    for i=1:5
        x=imulti0(a{i}); y=imulti0(b{i}); idx=y<x;x(idx)=y(idx);
        h=imulti1(a{i}); g=imulti1(b{i}); idx=g>h;h(idx)=g(idx);
        varargout{i}=imulti(x,h);
    end
end
end

function [A,L,U,q,e]=factors(N,M,l,w,nmax)
m=numel(l);
sigma=enclose(l,'root',N*M);
f=multi.zeros(1,nmax+1,'like',l);
v=multi.ones(1,m,'like',l);
for i=1:nmax+1
    f(i)=w*v.';
    if i<=nmax,v=v.*sigma;end
end
positive(f);
q=multi.zeros(m,nmax+1,'like',l);e=q;
j=1:nmax+1-N;
q(1,j)=f(j+N)./f(j);
for k=1:m-1
    j=1:nmax+1-k*(M+N);
    e(k+1,j)=q(k,j+M)-q(k,j)+e(k,j+N);
    positive(e(k+1,j));
    j=1:nmax+1-k*(M+N)-N;
    q(k+1,j)=(e(k+1,j+N)./e(k+1,j)).*q(k,j+M);
    positive(q(k+1,j));
end
L=multi.zeros(m,m,M*(N-1)+1,'like',l);
U=multi.zeros(m,m,N*(M-1)+1,'like',l);
I=multi.eye(m,'like',l);
for i=1:size(L,3)
    b=I;
    for j=2:m,b(j,j-1)=e(j,i);end
    L(:,:,i)=b;
end
for i=1:size(U,3)
    b=diag(q(:,i));
    for j=2:m,b(j-1,j)=1;end
    U(:,:,i)=b;
end
A=I;
for i=0:N-1,A=A*L(:,:,M*i+1);end
for i=M-1:-1:0,A=A*U(:,:,N*i+1);end
if m==1,A=l;end
end

function positive(v)
if ~all(v>0,'all')
    error('libis:multi:unverified','Could not certify a positive dhToda factor.');
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

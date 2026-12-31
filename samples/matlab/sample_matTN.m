function [A,L,R,q,e]=sample_matTN(lambda,N,M)
% SAMPLE_MATTN  Evaluate the unit-weight dhToda factors.
%   For separated positive real intervals the bounds enclose the family
%   generated with those spectra. Entries of a realization are correlated.
validateattributes(N,{'double'},{'scalar','positive','integer','finite'});
validateattributes(M,{'double'},{'scalar','positive','integer','finite'});
if ~isreal(lambda) || numel(size(lambda))~=2 || ~any(size(lambda)==1) || ~numel(lambda)
    error('libis:multi:shape','Expected a nonempty real vector.');
end
if size(lambda,1)>1, lambda=lambda.'; end
interval=isa(lambda,'multi') && get_type(lambda)=='R';
if interval
    [A,L,R,q,e]=libis_dht_interval(N,M,lambda,multi.ones(size(lambda),'like',lambda));
    return
end
m=length(lambda);
nmax=(M+N)*(m-1)+M*N;
if max([m*(nmax+1),m*m*(M*(N-1)+1),m*m*(N*(M-1)+1)])>double(intmax('int32'))
    error('libis:multi:range','Factor arrays are too large.');
end
if isa(lambda,'multi')
    zero=@multi.zeros; one=@multi.ones; unit=@multi.eye;
else
    zero=@zeros; one=@ones; unit=@eye;
end
f=zero(1,nmax+1,'like',lambda);
c=one(1,m,'like',lambda);
q=zero(m,nmax+1,'like',lambda);
e=zero(m,nmax+1,'like',lambda);
R=zero(m,m,N*(M-1)+1,'like',lambda);
L=zero(m,m,M*(N-1)+1,'like',lambda);

%% operations
sigma=lambda.^(1/(N*M));
n=0;
while n<=(M+N)*(m-1)+M*N
    f(n+1)=c*(sigma.^n)';
    n=n+1;
end
n=0;
while n<=(M+N)*(m-1)+(N-1)*M
    e(1,n+1)=0;
    n=n+1;
end
n=0;
while n<=(M+N)*(m-1)+(M-1)*N
    q(1,n+1)=f(n+N+1)/f(n+1);
    n=n+1;
end
k=1;
while k<=m-1
    n=0;
    while n<=(M+N)*(m-k-1)+M*N
        e(k+1,n+1)=q(k,n+M+1)-q(k,n+1)+e(k,n+N+1);
        n=n+1;
    end
    n=0;
    while n<=(M+N)*(m-k-1)+(M-1)*N
        q(k+1,n+1)=(e(k+1,n+N+1)/e(k+1,n+1))*q(k,n+M+1);
        n=n+1;
    end
    k=k+1;
end
n=0;
while n<=M*(N-1)
    L(:,:,n+1)=sample_bidiag_lower(e(2:end,n+1));
    n=n+1;
end
n=0;
while n<=N*(M-1)
    R(:,:,n+1)=sample_bidiag_upper(q(:,n+1));
    n=n+1;
end
A=unit(m,'like',lambda);
n=0;
while n<=N-1
    A=A*L(:,:,M*n+1);
    n=n+1;
end
n=0;
while n<=M-1
    A=A*R(:,:,N*(M-1-n)+1);
    n=n+1;
end

if m==1, A=lambda; end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

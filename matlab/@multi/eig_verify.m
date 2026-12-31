function varargout=eig_verify(A,prec,debug)
% EIG_VERIFY  Verify all normalized eigenpairs, including for a single output.
%   d=eig_verify(A)   [V,d,EV,Ed]=eig_verify(A,prec,debug)
%   Use a nonempty square matrix. d is a column vector.
%   Defaults are 128 bits and debug=0. For interval matrices, V,d are
%   rectangles and EV,Ed bound the separate real and imaginary radii.
%   Interval verification validates debug but does not use it for tracing.
if nargin<2, prec=128; end
if nargin<3, debug=0; end
if nargout>4, error('libis:multi:outputs','At most four outputs.'); end
t=get_type(A);
if any(t=='dz'), A=multi.from(A,get_type(t,'r')); end
if ~any(t=='RC')
    raw=cell(1,max(1,nargout));
    [raw{:}]=multi_mex('eig_verify',max(bits(A),get_default_prec()),0,A.data,prec,debug);
    varargout=cellfun(@multi,raw,'UniformOutput',false);
    return
end
validateattributes(prec,{'double'},{'integer','scalar','>=',2,'<=',floor(double(intmax('int32'))/4)});
validateattributes(debug,{'double'},{'integer','scalar','nonnegative','finite'});
n=size(A,1);
if n==0 || size(A,2)~=n || numel(size(A))~=2
    error('libis:multi:shape','Expected a nonempty square matrix.');
end
p=max(prec,bits(A));
for work=[p 2*p]
    if work>double(intmax('int32')), break; end
    try
        [V,d]=verifyAll(multi.from(A,'C','Precision',work));
        if nargout<=1
            varargout={d};
        else
            varargout={V,d};
            if nargout>=3, varargout{3}=radius(V); end
            if nargout>=4, varargout{4}=radius(d); end
        end
        return
    catch err
        if ~startsWith(err.identifier,'MATLAB:multi_mex') && ~strcmp(err.identifier,'libis:multi:unverified')
            rethrow(err)
        end
    end
end
error('libis:multi:unverified','Unable to verify all separated eigenpairs.');
end

function [V,d]=verifyAll(A)
% Replace one eigenvector component by lambda in the unknown vector.
% P is fixed. Uniform contraction of u-P*F(u) on the complex polydisc
% follows from ||P*F(center)|| + ||I-P*J(box)||*h < h.
n=size(A,1);
I=multi.eye(n,'like',A);
M=imulti_mid(A);
[V0,D]=eig(M);
V=multi.zeros(n,'like',A);
d=multi.zeros(n,1,'like',A);
for k=1:n
    v=V0; v.data=V0.data(:,k);
    lambda=D; lambda.data=D.data(k,k);
    [~,j]=max(abs(double(v)));
    fixed=v; fixed.data=v.data(j);
    require(fixed~=0 && all(isfinite(v),'all') && isfinite(lambda));
    v=v./fixed;
    one=multi.ones(1,'like',v); v.data(j)=one.data;
    v=imulti(v); lambda=imulti(lambda);
    J=A-lambda.*I;
    minus=-v; J.data(:,j)=minus.data;
    P=inv(imulti_mid(J));
    require(all(isfinite(P),'all'));
    P=imulti(P);
    g=norm(P*(A*v-lambda.*v),Inf);
    % A is fixed for this verification attempt, including its precision.
    if k==1
        p=bits(A);
        floorRadius=multi.from(2^(-min(900,p-1)),'r','Precision',p);
    end
    h=max(2*imulti1(g),floorRadius);
    ok=false;
    for step=1:8
        delta=imulti(-h,h);
        box=complex(delta,delta);
        U=v+box; U.data(j)=oneInterval(v);
        L=lambda+box;
        J=A-L.*I;
        minus=-U; J.data(:,j)=minus.data;
        q=norm(I-P*J,Inf);
        if g+q.*h<h, ok=true; break; end
        if ~(q<1), break; end
        h=h*2;
    end
    require(ok);
    for m=1:k-1
        prev=d; prev.data=d.data(m);
        require(real(prev)<real(L) || real(L)<real(prev) || imag(prev)<imag(L) || imag(L)<imag(prev));
    end
    V.data(:,k)=U.data;
    d.data(k)=L.data;
end
end

function raw=oneInterval(v)
x=multi.ones(1,'like',v);
raw=x.data;
end

function require(tf)
if ~tf, error('libis:multi:unverified','No separated contraction certificate.'); end
end

function e=radius(x)
delta=x-imulti(imulti_mid(x));
e=complex(imulti_mag(real(delta)),imulti_mag(imag(delta)));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

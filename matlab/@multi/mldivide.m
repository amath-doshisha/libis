function z=mldivide(x,y)
% MLDIVIDE  Solve x*z=y. A scalar coefficient uses elementwise division.
%   Nonscalar r,c,R,C coefficients must be square. Nonempty interval
%   systems require a contraction bound below one at working or doubled precision.
[a,b,t,p]=multi.align(x,y);
if isscalar(a), z=b./a; return; end
if any(t=='dz')
    multi.requireNearest();
    z=multi.from(a.data\b.data,t);
    return
end
n=size(a,1);
if numel(size(a))~=2 || numel(size(b))~=2 || n~=size(a,2) || n~=size(b,1)
    error('libis:multi:shape','Expected square coefficients and matching right-hand sides.');
end
if ~n || ~size(b,2), z=b; return; end
if any(t=='rc')
    z=b;
    z.data=multi_mex('mldivide',p,get_default_round_mode(),a.data,b.data);
    return
end
for prec=[p,2*p]
    if prec>double(intmax('int32')), break; end
    A=multi.from(a,t,'Precision',prec);
    B=multi.from(b,t,'Precision',prec);
    try
        P=inv(imulti_mid(A));
        if ~all(isfinite(P),'all'), continue; end
        X=P*imulti_mid(B);
        if ~all(isfinite(X),'all'), continue; end
    catch err
        if ~startsWith(err.identifier,'MATLAB:multi_mex'), rethrow(err); end
        continue
    end
    % All operations after choosing P,X use intervals, including 1-q.
    P=imulti(P); X=imulti(X);
    q=norm(multi.eye(n,'like',A)-P*A,Inf);
    if ~(q<1), continue; end
    f=max(abs(P*(B-A*X)),[],1);
    rho=imulti1(f./(1-q));
    delta=imulti(-rho,rho);
    if t=='C', delta=complex(delta,delta); end
    z=X+delta;
    return
end
error('libis:multi:unverified','Could not prove regularity and solution bounds.');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function z=power(x,y)
% POWER  Elementwise powers. Integer exponents take priority over principal values.
%   For interval arithmetic, exact integer exponents must have magnitude
%   at most flintmax. A zero-containing interval base requires a nonnegative integer or strictly positive
%   real part of the exponent. Zero to the zeroth power is one.
[sz,sa,sb,same]=multi.binaryShape(x,y,true);
[a,b,t,p]=multi.align(x,y);
if any(t=='dz')
    multi.requireNearest();
    v=a.data.^b.data;
    if ~isreal(v), t='z'; end
    z=multi.nativeResult(a,v,t);
    return
end
if any(t=='rc')
    z=multi.binaryAligned('power',a,b,t,p,sz,sa,sb,same);
    return
end
if any(sz==0)
    z=multi.zeros(sz,'Type',t,'Precision',p);
    return
end
[u,v]=multi.expandData(a,b,sz,sa,sb);
z=multi.zeros(sz,'Type',t,'Precision',p);
outType=t;
for k=1:numel(u)
    a.data=u(k); b.data=v(k);
    w=scalarPower(a,b,p);
    wt=get_type(w);
    if wt=='C' && outType=='R'
        z=complex(z);
        outType='C';
    elseif wt~=outType
        w=complex(w);
    end
    z.data(k)=w.data;
end
end

function z=scalarPower(x,y,p)
lo=imulti0(y);
e=real(lo);
if lo==imulti1(y) && imag(y)==0 && fix(e)==e
    if abs(e)>flintmax, error('libis:multi:range','Integer exponent exceeds flintmax.'); end
    n=double(e);
    z=multi.ones(1,'like',x);
    if n==0, return; end
    if n<0
        if multi.containsZero(x), error('libis:multi:domain','Negative power of zero.'); end
        x=z./x; n=-n;
    end
    if isreal(x) && mod(n,2)==0, x=abs(x); end
    while n>0
        if mod(n,2), z=z.*x; end
        n=floor(n/2);
        if n>0, x=x.*x; end
    end
elseif y==0.5
    z=sqrt(x);
elseif ~multi.containsZero(x)
    z=exp(y.*log(x));
else
    if e<=0, error('libis:multi:domain','Zero base requires positive real exponent.'); end
    upper=imulti1(abs(x));
    if upper==0, z=x; return; end
    bound=exp(real(y).*log(imulti(upper)));
    if isreal(x) && imulti0(x)>=0
        z=imulti(multi.from(0,'r','Precision',p),imulti1(bound));
    else
        piBox=angle(multi.from(-1,'R','Precision',p));
        radius=imulti1(bound.*exp(piBox.*abs(imag(y))));
        side=imulti(-radius,radius);
        z=complex(side,side);
    end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

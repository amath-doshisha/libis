function test_multi_six()
% Six-way promotion and directional explicit conversion are distinct.
tags='dzrcRC';
expected=['dzrcRC';'zzccCC';'rcrcRC';'ccccCC';'RCRCRC';'CCCCCC'];
for i=1:6
    t=tags(i);
    x=multi.from([1 2],t);
    m=multi.from([1 2;3 4],t);
    assert(get_type(diag(m))==t && get_type(trace(m))==t && double(trace(m))==5);
    assert(isa(multi_cast(x,t),'double')==any(t=='dz'));
    assert(get_type(x+1)==t && get_type(1+x)==t);
    assert(get_type(x+1i)==get_type(t,'z') && get_type(1i+x)==get_type(t,'z'));
    reject(@() subsasgn(x,substruct('.','data'),[]),'libis:multi:readonly');
    assert(get_type(x)==t && get_type(multi(x))==t);
    assert(isequal(double(x),[1 2]));
    assert(isreal(x)==any(t=='drR'));
    assert(isequal(size(get_prec(x)),[1 2]));
    e=multi.zeros(0,3,'Type',t);
    assert(length(e)==0 && get_type(e)==t && isequal(size(e),[0 3]));
    a=multi.ones([2 3 4],'like',x);
    [m,n]=size(a);
    assert(m==2 && n==12 && get_type(a(:,end))==t);
    assert(get_type(a([]))==t && numel(a)==24);
    assert(get_type(multi.eye(2,3,'like',a))==t);
    assert(get_type(x.')==t && get_type(x')==t);
    assert(get_type(trace(multi.zeros(0,'like',x)))==t);
    assert(isequal(double(sum(e)),[0 0 0]));
    assert(isequal(double(sum(a,2)),3*ones(2,1,4)));
    b=x; b(4)=x(1); assert(isequal(double(b),[1 2 0 1]));
    b(3)=[]; assert(isequal(double(b),[1 2 1]));
    for j=1:6
        u=tags(j);
        assert(get_type(x,u)==expected(i,j));
        v=multi.from([3;4],u);
        for op={'plus','minus','times'}
            w=feval(op{1},x,v);
            assert(get_type(w)==expected(i,j));
            assert(isequal(double(w),feval(op{1},[1 2],[3;4])));
        end
        w=x*v;
        assert(get_type(w)==expected(i,j) && double(w)==11);
        assert(isequal(x==v,false(2)));
        assert(get_type([x v.'])==expected(i,j));
        if any(t=='zcC') && any(u=='drR') || any(t=='RC') && ~any(u=='RC')
            reject(@() multi.from(x,u),'libis:multi:lossy');
        else
            y=multi.from(x,u);
            assert(get_type(y)==u && isequal(double(y),[1 2]));
        end
    end
end
reject(@() get_type('?', 'C'),'libis:multi:type');
x=multi.from(1,'r','Precision',128);
assert(get_prec(multi(x))==128);
x=imulti(2,8);
assert(double(imulti_rad(multi(x)))==3);
reject(@() multi.nan(1,'Type','R'),'libis:multi:domain');
reject(@() multi.inf(1,'Type','C'),'libis:multi:domain');
z=multi.from([1i 2i],'z');
assert(isequal(double(z.'),[1i;2i]) && isequal(double(z'),[-1i;-2i]));
a=imulti(1,2); b=imulti(2,3);
assert(a<=b && ~(a<b) && a==a && ~(a<=a));
reject(@() a./imulti(-1,1),'libis:multi:domain');
reject(@() ~imulti(0,1),'libis:multi:domain');
reject(@() z<1,'libis:multi:unsupported');
x=multi.from([1 2],'d'); x(1)=imulti(1,3);
assert(get_type(x)=='R' && double(imulti1(x(1)))==3);
a=imulti([0 6],[10 7]);
assert(double(imulti0(max(a)))==6 && double(imulti1(max(a)))==10);
reject(@() imulti(3,2),'libis:multi:domain');
assert(imag(double(multi.inf(1,'Type','c')))==0);
assert(imag(double(multi.nan(1,'Type','c')))==0);
for t='RC'
    a=multi.from('0.1',t,'Precision',128);
    assert(get_type(a)==t && get_prec(a)==128);
    assert(real(imulti0(a))<real(imulti1(a)));
    assert(imulti0(real(a)*10)<=1 && imulti1(real(a)*10)>=1);
end
reject(@() multi.from('1.2x','R'),'libis:multi:decimal');
a=imulti(-1+3i,2+4i);
v=norm(a);
assert(get_type(v)=='R' && imulti0(v)==3 && imulti1(v).*imulti1(v)>=20);
assert(norm(imulti([3 4]))==5);
assert(norm(imulti([0 2]),3)==2);
A=imulti(diag([2 1]),diag([4 1]));
v=A\[1;1];
assert(imulti0(v(1))<=0.25 && imulti1(v(1))>=0.5);
assert(get_type(inv(A))=='R');
reject(@() norm(A),'libis:multi:unsupported');
w=sqrt(imulti(-4,9));
assert(get_type(w)=='C' && imulti1(real(w))>=3 && imulti1(imag(w))>=2);
w=angle(imulti(-1-1i,-1+1i));
assert(imulti0(w)<-3 && imulti1(w)>3);
assert(imulti1(sin(imulti(0,4)))==1);
reject(@() tan(imulti(1,2)),'libis:multi:domain');
assert(isfinite(tan(imulti(1+1i,2+1i))));
reject(@() log(imulti(-1,1)),'libis:multi:domain');
for f={@sin,@cos,@tan,@sinh,@cosh,@tanh,@asin,@acos,@atan,@asinh,@acosh,@atanh,@exp,@log,@log2,@log10,@sqrt}
    z=0.25+0.5i;
    w=f{1}(imulti(z)); ref=f{1}(z);
    assert(abs(double(w)-ref)<1e-12,func2str(f{1}));
end
w=imulti(-2,3).^2;
assert(imulti0(w)==0 && imulti1(w)==9);
assert(imulti(0).^0==1 && imulti(0)^0==1);
reject(@() imulti(-1,1).^(-2),'libis:multi:domain');
reject(@() imulti(2)^imulti(2),'libis:multi:unsupported');
w=imulti(0,2).^imulti(1,2);
assert(imulti0(w)==0 && imulti1(w)>=4);
w=imulti([-4 9]).^0.5;
assert(get_type(w)=='C' && isequal(double(w),[2i 3]));
A=imulti(diag([1 3]));
d=eig(A);
assert(get_type(d)=='C' && isequal(double(d),[1;3]));
[V,d,EV,Ed]=eig_verify(A);
assert(get_type(V)=='C' && get_type(d)=='C' && get_type(EV)=='c' && get_type(Ed)=='c');
[V,D]=eig(A);
assert(isequal(size(D),[2 2]));
J=imulti([1 1;0 1]);
d=eig(J);
assert(d(1)==d(2));
reject(@() eig_verify(J),'libis:multi:unverified');
T=imulti([2 1;1 2]);
[V,d]=eig_verify(T);
assert(norm(sort(real(double(d)))-[1;3])<1e-12);
A=imulti(diag([1 3]),diag([1.01 3.01]));
d=eig_verify(A);
assert(get_type(d)=='C');
A=imulti([0 -1;1 0]);
d=eig(A);
assert(all(imulti0(imag(d))<=-1 & imulti1(imag(d))>=1));
for t='dzrcRC'
    v=multi.from(1,t);
    assert(~isempty(num2str(v,'%.5g')));
    assert(isempty(num2str(multi.zeros(2,0,'Type',t))));
end
reject(@() plot(imulti(1)),'libis:multi:lossy');
assert(isequal(fix10([0 12.75i -12.75],[1 2 2]),[0 12i -12]));
assert(fix2(eps(0),1)==eps(0));
for t=tags
    a=multi.from(1.375,t);
    b=fix2(a,3);
    assert(get_type(b)==t && double(b)==1.25);
end
a=imulti(1.25,1.375);
[b,k]=imulti_fix2(a);
assert(k==3 && double(b)==1.25);
[b,k]=imulti_fix10(a);
assert(k==1 && double(b)==1);
[b,k]=imulti_fix2(imulti(1.25+2i,1.375+2i));
assert(k==3 && double(b)==1.25+2i);
reject(@() fix10([1 2],[1;2]),'libis:multi:digits');
reject(@() imulti_fix2(imulti(-1,1)),'MATLAB:multi_mex');
assert(index_to_ith([1 2],[2 3])==3 && isequal(ith_to_index(3,[2 3]),[1 2]));
[ok,sz]=query_compatible_dims([0 2],[1 2]);
assert(ok && isequal(sz,[0 2]));
a=multi.from(diag([1 2]),'d');
[v,d]=a(:,:).eig();
assert(isequal(double(a*v),double(v*d)));
r=imulti(1,2);
reject(@() multi_mex('sqrt',64,0,r.data),'MATLAB:multi_mex');
reject(@() multi_mex('power',64,0,a.data,r.data),'MATLAB:multi_mex');
assert(contains(help('multi.from'),'Precision'));
assert(contains(help('multi.eig'),'interval'));
assert(contains(help('imulti_fix2'),'significant'));
precision_cases();
spectrum_cases();
disp('SIX TYPES PASS')
end

function spectrum_cases()
% Nodes 1 and 64 give exact sixth roots. f(n)=1+3*2^n.
l=imulti([1 64]);w=imulti([1 3]);
for N=[2 3]
    M=5-N;
    [A,L,U,q,e]=libis_dht_interval(N,M,l,w);
    assert(size(L,3)==M*(N-1)+1 && size(U,3)==N*(M-1)+1);
    assert(all(A==matgen_dhToda(N,M,l,w),'all'),'Factor and public paths disagree.');
    f=@(n)1+3*2^n;
    for n=0:11-N
        covers(q(1,n+1)*f(n),f(n+N));
    end
    for n=0:6
        covers(e(2,n+1)*(f(n+M)*f(n)),f(n+M+N)*f(n)-f(n+N)*f(n+M));
    end
    covers(trace(A),65);
    covers(A(1,1)*A(2,2)-A(1,2)*A(2,1),64);
end
B=matgen_dhToda(1,1,imulti([1 3],[1.001 3.001]),imulti([1 2],[1.001 2.001]));
covers(trace(B),4);covers(trace(B),4.001);
assert(matgen_dhToda(2,3,imulti(1,3),1)==imulti(1,3));
reject(@()matgen_dhToda(1,1,imulti([1 2],[2 3]),w),'libis:multi:domain');
reject(@()matgen_dhToda(1,1,l,imulti([0 1])), 'libis:multi:domain');
reject(@()matgen_dhToda(1,1,complex(l),w),'libis:multi:unsupported');
end

function covers(x,n)
assert(imulti0(x)<=n && imulti1(x)>=n);
end

function precision_cases()
old=get_default_prec();
mode=get_default_round_mode();
c1=onCleanup(@() set_default_prec(old));
c2=onCleanup(@() set_default_round_mode(mode));
for p=[53 64 128 256]
    set_default_prec(p);
    for rnd=[-1 0 1]
        set_default_round_mode(rnd);
        for t='rc'
            a=multi.from(1,t);
            h=multi.from(2^(-p),t);
            b=a+h;
            assert(get_prec(b)==p && b-a==(rnd>0)*2^(1-p));
            assert((-a-h)+a==-(rnd<0)*2^(1-p));
            assert(get_exp(a)==1 && get_sign(-a)==-1);
        end
        for t='RC'
            a=multi.from(1,t)+multi.from(2^(-p),t);
            assert(real(imulti0(a))==1 && real(imulti1(a))-1==2^(1-p));
        end
        if rnd~=0
            reject(@() sin(multi.from(1,'d')),'libis:multi:unsupported');
            reject(@() sum(multi.from([1 2],'z')),'libis:multi:unsupported');
        end
    end
end
set_default_round_mode(0);
assert(get_sign(imulti(-3+1i,1+5i))==-1);
reject(@() multi.from(multi.from('1e400','r'),'d'),'libis:multi:range');
reject(@() multi.from(multi.from('1e-400','c'),'z'),'libis:multi:range');
end

function reject(f,id)
try
    f();
catch e
    assert(strcmp(e.identifier,id),e.message);
    return
end
error('Expected rejection')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

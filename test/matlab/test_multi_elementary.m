function test_multi_elementary()
old=get_default_prec();
cleanup=onCleanup(@() set_default_prec(old));
ops={@sin,@cos,@tan,@sinh,@cosh,@tanh,@asin,@acos,@atan,@asinh,@acosh,@atanh};
for p=[53 128 256]
    set_default_prec(p);
    for op=ops
        f=op{1};
        for arg={[-2 -.3 0;.25 .5 2], [1+2i -1+2i;1-2i -1-2i], ...
                 reshape(1:8,2,2,2)/10, [2i -2i .5i -.5i 2 -2]}
            x=arg{1};
            y=f(multi(x));
            assert(isequal(size(y),size(x)));
            err=abs(double(y)-f(x));
            assert(all(err(:)<1e-12),'%s failed at %d bits for %s: %s vs %s', ...
                func2str(f),p,mat2str(x(:)),mat2str(double(y(:))),mat2str(reshape(f(x),[],1)));
        end
        I=imulti(0,0.5);
        Y=f(I);
        for point=[0 0.25 0.5]
            ref=f(point);
            assert(double(imulti0(real(Y)))<=real(ref)+1e-14);
            assert(double(imulti1(real(Y)))>=real(ref)-1e-14);
            assert(double(imulti0(imag(Y)))<=imag(ref)+1e-14);
            assert(double(imulti1(imag(Y)))>=imag(ref)-1e-14);
        end
    end
    assert(double(norm(multi([3 4])))==5);
    assert(double(trace(multi([1+2i 3;4 5])))==6+2i);
    assert(double(trace(multi(7)))==7);
    x=multi('0.25');
    assert(abs(double(sin(x).^2+cos(x).^2-1))<2^(5-p));
end
disp('ELEMENTARY PASS')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

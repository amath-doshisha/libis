function test_multi_records()
for p=[2 53 63 64 65 127 128 129 256 512 1024]
    x=multi_mex('get_multi',p,0,[1 -2; 0.5 -0.25]);
    assert(isa(x(1).r_prec,'int64') && x(1).r_prec==p);
    assert(isa(x(1).r_exp,'int64') && isa(x(1).r_sign,'int32'));
    assert(isa(x(1).r_digits,'uint64'));
    assert(isequal(x,multi_mex('get_multi',p,0,x)));
    % Distinguish swapped components and changes to column-major order.
    values=complex([1 -2; 0.5 -0.25],[-4 0.125; 8 -16]);
    records=multi_mex('get_multi',p,0,values);
    assert(isequal(records,multi_mex('get_multi',p,0,records)));
    assert(isequal(values,multi_mex('get_d',p,0,records)));
    z=multi_mex('get_multi',p,0,complex(1,-2));
    assert(isequal(z,multi_mex('get_multi',p,0,z)));
    assert(multi_mex('get_d',p,0,z)==complex(1,-2));
end
for v=[0 -0.0 Inf -Inf NaN]
    x=multi_mex('get_multi',65,0,v);
    x.r_digits(:)=intmax('uint64');
    y=multi_mex('get_multi',65,0,x);
    assert(all(y.r_digits==0));
    a=multi_mex('get_d',65,0,y);
    assert(isequaln(a,v));
    if v==0, assert(1/a==1/v); end
end
x=multi_mex('get_multi',65,0,1);
bad={x,x,x,x,x,x,x,x};
bad{1}.r_prec=intmax('int64');
bad{2}.r_sign=int32(0);
bad{3}.r_exp=intmax('int64');
bad{4}.r_digits(end)=0;
bad{5}.r_digits(1)=1;
bad{6}.r_digits=bad{6}.r_digits(1:end-1);
bad{7}.r_exp=int64(2147483648);
bad{8}.r_exp=int64(-2147483649);
for k=1:numel(bad)
    failed=false;
    try
        a=multi_mex('get_d',65,0,bad{k});
    catch e
        failed=startsWith(e.identifier,'MATLAB:multi_mex');
    end
    assert(failed && multi_mex('get_d',65,0,x)==1);
end
for k=7:8
    failed=false;
    try
        raw=multi_mex('get_exp',64,0,bad{k}); %#ok<NASGU>
    catch err
        failed=startsWith(err.identifier,'MATLAB:multi_mex');
    end
    assert(failed);
end
for pair={{Inf},{NaN},{3,2},{1+2i,2+1i},{0,Inf},{[1 2],3}, ...
        {multi_mex('get_multi',128,0,1+eps),multi_mex('get_multi',128,0,1)}, ...
        {multi_mex('get_multi',128,0,1+2i),multi_mex('get_multi',128,0,2+1i)}}
    failed=false;
    try
        raw=multi_mex('get_imulti',2,0,pair{1}{:}); %#ok<NASGU>
    catch err
        failed=startsWith(err.identifier,'MATLAB:multi_mex');
    end
    assert(failed && multi_mex('get_d',65,0,x)==1);
end
disp('MULTI RECORDS PASS')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

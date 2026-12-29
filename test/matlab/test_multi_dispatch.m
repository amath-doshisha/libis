function test_multi_dispatch()
% Direct gateway checks deliberately bypass MATLAB method argument checks.
a=multi(8);
assert(double(log2(a))==3);
assert(double(log(multi(1)))==0 && double(exp(multi(0)))==1);
assert(abs(double(log10(multi(100)))-2)<1e-13);
assert(isequal(double(log2(multi([1 2;4 8]))),[0 1;2 3]));
assert(isequal(double(multi.eye(2)),eye(2)));
assert(isequal(double(multi.ones(2,3)),ones(2,3)));
assert(isequal(double(multi.zeros(1,2)),zeros(1,2)));
assert(isequal(double(a./multi(2)),4));
assert(isequal(double(a.^multi(2)),64));
% Compare dynamic command and dimension forwarding with MATLAB.
for dims = {{3}, {2,3}, {[2 3]}}
    args=dims{1};
    for op = {'zeros','ones','eye','nan','inf'}
        name=op{1};
        expected=feval(name,args{:});
        actual=multi(['set_' name],'r',args{:});
        assert(isequaln(double(actual),expected),name);
    end
end
b=multi([2 1;1 2]);
before=multi_mex('get_multi',128,0,1/3);
bad={@() multi_mex('log2',64,1,a.data,a.data), ...
     @() multi_mex('plus',64,1,a.data), ...
     @() multi_mex('missing',64,1,a.data), ...
     @() multi_mex('get',64,1,a.data,'rr'), ...
     @() multi_mex('eig',64,1,b.data,1), ...
     @() multi_mex('eig_verify',64,1,b.data,2+1i), ...
     @() multi_mex('get_multi',64,1,1,2), ...
     @() multi_mex('set_eye',64,1,'r',2,2,2), ...
     @() multi_mex('set_zeros',64,1,'a',2), ...
     @() too_many(b.data)};
for k=1:numel(bad)
    failed=false;
    try
        unused=bad{k}(); %#ok<NASGU>
    catch e
        failed=startsWith(e.identifier,'MATLAB:multi_mex');
    end
    assert(failed,'Unexpected gateway result for rejection case %d',k);
    assert(isequal(before,multi_mex('get_multi',128,0,1/3)));
    assert(double(log2(a))==3);
end
% Reject inside the handler after changing precision and rounding.
rect=multi(ones(2,3));
for k=1:16
    failed=false;
    try
        unused=multi_mex('eig',53,(-1)^k,rect.data); %#ok<NASGU>
    catch e
        failed=startsWith(e.identifier,'MATLAB:multi_mex');
    end
    assert(failed && isequal(before,multi_mex('get_multi',128,0,1/3)));
    assert(isequal(double(rect+rect),2*ones(2,3)));
end
disp('DISPATCH PASS')
end

function x=too_many(data)
[x,~,~]=multi_mex('eig',128,0,data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

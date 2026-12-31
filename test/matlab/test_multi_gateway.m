function test_multi_gateway()
A = multi([1 2; 3 4]);
assert(isequal(double(A+A),[2 4; 6 8]));
assert(isequal(double(A*A),[7 10; 15 22]));
z = multi(2+3i);
assert(double(+z)==2+3i);
assert(double(absc(-z))==2+3i);
assert(~multi(0) && (multi(1) & multi(2)) && (multi(0) | multi(1)));
assert(double(z*z)==-5+12i);
assert(abs(double(angle(z))-atan2(3,2))<1e-14);
assert(abs(double(angle(multi(-1)))-pi)<1e-14);
for x = [0 Inf -Inf NaN]
    v = multi(x);
    assert(isequaln(double(v),x));
    assert(all(v.data.r_digits==0));
end
v = multi(1);
for t='dzrcRC'
    empty=multi_mex('set_zeros',128,0,t,0,3);
    assert(isequal(size(empty),[0 3]));
    if isstruct(empty)
        names=fieldnames(empty);
        invalid=cell2struct(cell(numel(names),0,3),[names(1:end-1);{'wrong'}],1);
        reject(@() multi_mex('get_prec',128,0,invalid));
    end
end
reject(@() multi_mex('get_prec',128,0,struct([])));
reject(@() multi_mex('set_zeros',128,0,'r',65536));
bad = v.data;
bad.r_digits = uint64([]);
reject(@() multi_mex('get_d',128,0,bad));
reject(@() eig(multi(ones(3,2))));
reject(@() multi_mex('get_multi',128,0,sparse(eye(2))));
reject(@() multi_mex('get_multi',NaN,0,1));
reject(@() multi_mex('set_zeros',128,0,'r',65536,65536));
reject(@() multi_mex('get_d',128,0));
assert(double(multi(2)+multi(3))==5);
B=multi([2 1;1 2]);
assert(norm(sort(real(double(eig(B))))-[1;3])<1e-12);
[V,D]=eig(B);
assert(isequal(size(double(D)),[2,2]));
assert(norm(double(B)*double(V)-double(V)*double(D))<1e-12);
assert(norm(sort(real(diag(double(D))))-[1;3])<1e-12);
[V,D,E]=eig_verify(B,53);
assert(all(isfinite(double(E)),'all'));
assert(norm(double(B)*double(V)-double(V)*diag(double(D)))<1e-12);
[V,D,EV,ED]=eig_verify(B,53);
assert(norm(sort(real(double(D)))-[1;3])<1e-12);
assert(norm(double(B)*double(V)-double(V)*diag(double(D)))<1e-12);
assert(all(isfinite(double(EV)),'all') && all(isfinite(double(ED)),'all'));
G=matgen_dhToda(1,1,multi([1;3]),multi([1;1]));
assert(norm(sort(eig(double(G)))-[1;3])<1e-12);
interval=imulti(2,8);
assert(double(imulti_mid(interval))==5);
assert(double(imulti_rad(interval))==3);
test_multi_records();
test_multi_dispatch();
test_multi_elementary();
test_multi_six();
disp('GATEWAY PASS')
end

function reject(f)
try
    f();
catch e
    assert(startsWith(e.identifier,'MATLAB:multi_mex'));
    return
end
error('Expected gateway rejection')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function basic()
% BASIC Multiply complex numbers and check both eigenpairs of a 2-by-2 matrix.
% Keep the calculation in multi and convert only for display and checks.
zd=multi.from(2+3i,'z');
assert(get_type(zd*zd)=='z' && double(zd*zd)==-5+12i);
z = multi(2 + 3i);
square = double(z * z);
fprintf('(2 + 3i)^2 = %g %+.0fi\n', real(square), imag(square));
assert(square == -5 + 12i);

% With two outputs, eig returns the eigenvalues on the diagonal of d.
a=multi([2 1;1 2]);
[v,d]=eig(a);
V=double(v);
D=double(d);
assert(isequal(size(V),[2 2]) && isequal(size(D),[2 2]));
assert(all(isfinite(V(:))) && all(isfinite(D(:))));
assert(norm(D-diag(diag(D)),inf)<1e-12);
assert(norm(sort(diag(D))-[1;3],inf)<1e-12);
A=double(a);
for k=1:2
    scale=(norm(A,inf)+abs(D(k,k)))*norm(V(:,k),inf);
    residual=norm(A*V(:,k)-D(k,k)*V(:,k),inf);
    assert(scale>0 && isfinite(scale) && residual/scale<1e-12);
end
fprintf('eigenvalues = %g, %g\n', sort(diag(D)));
disp('libis MATLAB sample passed')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

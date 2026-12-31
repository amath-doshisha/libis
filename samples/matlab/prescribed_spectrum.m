function prescribed_spectrum()
% Construct a band matrix with prescribed positive eigenvalues.
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
target = (1:5).';
[A,L,R] = sample_matTN(multi(target.'),2,3);
assert(size(L,3)==4 && size(R,3)==5);
values = sort(double(eig(A)));
assert(numel(values) == numel(target));
fprintf('Requested and computed eigenvalues:\n');
disp([target values(:)])
assert(norm(values(:)-target,inf) < 1e-10);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

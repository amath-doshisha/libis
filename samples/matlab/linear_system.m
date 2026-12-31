function linear_system()
% Solve a complex system and form the residual in the working type.
% Convert the residual to double before checking its infinity norm.
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
A = multi([3+1i 1; 2 4-1i]);
b = multi([1; 2i]);
Z=multi.from(A,'z'); rhs=multi.from(b,'z');
assert(norm(double(Z*(Z\rhs)-rhs),inf)<1e-12);
assert(norm(double((rhs.'/Z.')*Z.'-rhs.'),inf)<1e-12);
x = A\b;
residual = norm(double(A*x-b),inf);
fprintf('Residual (infinity norm): %.3e\n',residual);
assert(residual < 1e-30);
% Nonconjugate transposition converts the problem to a right division.
y = b.'/A.';
assert(norm(double(y-x.'),inf) < 1e-30);
disp(x)
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

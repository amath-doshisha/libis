function linear_system()
% Solve a complex system and check the residual before converting to double.
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
A = multi([3+1i 1; 2 4-1i]);
b = multi([1; 2i]);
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

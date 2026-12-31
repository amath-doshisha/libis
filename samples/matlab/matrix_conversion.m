function matrix_conversion()
% Convert a double matrix to multi and overwrite a single column.
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
d=multi.from([1 2;3 4],'d');
r=d;
r(:,1)=imulti([1;3],[2;4]);
assert(get_type(d)=='d' && get_type(r)=='R' && isequal(double(imulti1(r)),[2 2;4 4]));
A = multi([1 2; 3 4]);
B = A;
B(:,2) = [5; 6];
assert(isa(B,'multi') && isequal(double(B),[1 5; 3 6]));
assert(isequal(double(A),[1 2; 3 4]));
disp(double(B))
% A decimal string avoids rounding through a double before conversion.
disp(multi('0.1') - multi(0.1))
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

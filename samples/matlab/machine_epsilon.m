function machine_epsilon()
% Find the spacing above one by halving until rounding hides the increment.
mode=get_default_round_mode();
restoreMode=onCleanup(@() set_default_round_mode(mode));
set_default_round_mode(0);
d=multi.from(1,'d');
assert(d+eps(1)>d && d+eps(1)/2==d);
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
one = multi(1);
step = one;
for k = 1:bits
    if one + step/2 == one
        break
    end
    step = step/2;
end
assert(double(step) == 2^(1-bits));
assert(one + step > one && one + step/2 == one);
fprintf('Spacing above 1 at %d bits: %.6e\n',bits,double(step));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

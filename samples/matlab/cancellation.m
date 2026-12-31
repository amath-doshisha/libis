function cancellation()
% Since x^2 - 2*y^2 = 1, the exact polynomial value is 1.
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
a=multi.from(665857,'d'); b=multi.from(470832,'d');
fprintf('double: %.0f (exact value: 1)\n',double(a^4-4*b^2-4*b^4));
for bits = [53 64 128 256]
    set_default_prec(bits);
    x = multi(665857);
    y = multi(470832);
    z = x^4 - 4*y^2 - 4*y^4;
    fprintf('%3d bits: %.0f (exact value: 1)\n',bits,double(z));
    if bits >= 128
        assert(double(z) == 1);
    end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

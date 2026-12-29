function y=absc(x)
% Take the absolute value of each component independently.
if isreal(x)
    y=abs(x);
else
    y=complex(abs(real(x)),abs(imag(x)));
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

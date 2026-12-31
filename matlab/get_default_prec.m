function prec=get_default_prec()
% GET_DEFAULT_PREC  Return the current setting (default 64).
%   The result is an integer number of bits from 2 to 2^31-1.
global default_prec
if isempty(default_prec), default_prec=64; end
% Keep the original validator and diagnostics for every other input.
if isa(default_prec,'double') && isscalar(default_prec) && isreal(default_prec) && ...
        ~issparse(default_prec) && default_prec>=2 && default_prec<=2147483647 && ...
        fix(default_prec)==default_prec
    prec=default_prec;
    return
end
validateattributes(default_prec,{'double'},{'real','scalar','finite','integer','>=',2,'<=',double(intmax('int32'))});
prec=default_prec;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function set_default_prec(prec)
% SET_DEFAULT_PREC  Set default_prec after validation. Omit the input to reset.
%   Supply an integer from 2 to 2^31-1 bits. The reset value is 64 bits.
global default_prec
if nargin==0, prec=64; end
validateattributes(prec,{'numeric'},{'real','scalar','finite','integer','>=',2,'<=',double(intmax('int32'))});
default_prec=double(prec);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

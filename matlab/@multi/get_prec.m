function p=get_prec(x)
% GET_PREC  Return the maximum component precision of each element in bits.
p=multi_mex('get_prec',get_default_prec(),0,x.data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

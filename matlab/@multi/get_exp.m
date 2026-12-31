function y=get_exp(x)
% GET_EXP  Binary exponent of the largest component magnitude.
%   Uses interval midpoints. Zero and nonfinite values give zero.
y=multi_mex('get_exp',bits(x),0,x.data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

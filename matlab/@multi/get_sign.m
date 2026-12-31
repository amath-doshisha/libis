function y=get_sign(x)
% GET_SIGN  Sign of the real component, using midpoints for intervals.
y=multi_mex('get_sign',bits(x),0,x.data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function A=matgen_dhToda(N,M,lambda,c)
A=multi('matgen_dhToda',N,M,multi(lambda).data,multi(c).data);

%A=multi();
%A.data=multi_mex('matgen_dhToda',get_default_prec(),N,M,multi(lambda).data,multi(c).data);

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

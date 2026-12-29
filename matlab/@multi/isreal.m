function tf=isreal(A)
% ISREAL データの格納形式が実数型または実区間型かどうかを判定する。
if isa(A,'multi')
    tf=prod(isfield(A.data,{'r_digits','r_exp','r_prec','r_sign'}),'native') || prod(isfield(A.data,{'R0_digits','R0_exp','R0_prec','R0_sign','R1_digits','R1_exp','R1_prec','R1_sign'}),'native');
else
    tf=false; % 入力がmulti型以外ならそもそも呼ばれない
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

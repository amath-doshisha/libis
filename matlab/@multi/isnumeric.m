function tf=isnumeric(x)
% ISNUMERIC 多倍長配列が数値型かどうかを判定する。
if isa(x,'multi')
    tf=true;
else
    tf=false; % 入力がmulti型以外ならそもそも呼ばれない
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function y=imulti_mid(x)
% IMULTI_MID 区間の中点を要素ごとに返す。
cmd='imulti_mid';
if isa(x,'multi')
    y=multi(cmd,x.data);
else
    y=multi(cmd,multi(x).data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

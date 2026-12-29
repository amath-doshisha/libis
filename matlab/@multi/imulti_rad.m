function y=imulti_rad(x)
% IMULTI_RAD 区間の半径を要素ごとに返す。
cmd='imulti_rad';
if isa(x,'multi')
    y=multi(cmd,x.data);
else
    y=multi(cmd,multi(x).data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

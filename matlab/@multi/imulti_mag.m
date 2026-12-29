% y=imulgi_mag(x)
function y=imulti_mag(x)
cmd='imulti_mag';
if isa(x,'multi')
    y=multi(cmd,x.data);
else
    y=multi(cmd,multi(x).data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

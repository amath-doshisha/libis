% y=log2(x)
function y=log2(x)
cmd='log2';
if ~isa(x,'multi')
    x=multi(x);
end
y=multi(cmd,x.data);

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

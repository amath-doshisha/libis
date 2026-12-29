% y=floor(x)
function y=floor(x)
cmd='floor';
if ~isa(x,'multi')
    x=multi(x);
end
y=multi(cmd,x.data);

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

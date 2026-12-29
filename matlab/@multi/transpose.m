% y=x.'
function y=transpose(x)
if ~isa(x,'multi')
    x=multi(x);
end
y=multi((x.data)');

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

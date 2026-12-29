% y=x'
function y=ctranspose(x)
if ~isa(x,'multi')
    x=multi(x);
end
x=conj(x);
y=multi((x.data)');

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

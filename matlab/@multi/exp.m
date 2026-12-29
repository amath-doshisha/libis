function y=exp(x)
% Elementwise exp at the active multi precision.
cmd='exp';
y=multi(cmd,x.data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

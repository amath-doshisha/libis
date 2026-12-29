function y=log(x)
% Elementwise log at the active multi precision.
cmd='log';
y=multi(cmd,x.data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

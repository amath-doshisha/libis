function y=tanh(x)
% TANH Elementwise tanh of real or complex multi points.
y=multi('elementary',x.data,'tanh');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

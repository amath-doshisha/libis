function y=transpose(x)
% TRANSPOSE  Exchange rows and columns without conjugation.
y=multi.transformed(x,x.data.');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

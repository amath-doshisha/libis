function y=squeeze(x)
% SQUEEZE  Remove singleton dimensions using MATLAB row and column rules.
%   The stored type and precision are preserved.
y=multi.transformed(x,squeeze(x.data));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

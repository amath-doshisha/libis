function y=reshape(x,varargin)
% RESHAPE  Change shape without changing element order. Use [] for one inferred size.
%   The stored type and precision are preserved.
y=multi.transformed(x,reshape(x.data,varargin{:}));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

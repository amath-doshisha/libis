function y=all(x,varargin)
% ALL  Reduce truth values along the default dimension, dims or 'all'.
%   Reject only if an output truth value is indeterminate.
y=multi.reduceTruth('all',x,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function y=any(x,varargin)
% ANY  Reduce truth values along the default dimension, dims or 'all'.
%   Reject only if an output truth value is indeterminate.
y=multi.reduceTruth('any',x,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

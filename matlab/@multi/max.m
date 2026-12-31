function y=max(x,varargin)
% MAX  Reduce real interval endpoints independently. Complex intervals are rejected.
%   max(x), max(x,y), max(x,[],dim) return values only.
%   Two inputs always compare elementwise, including an empty operand.
%   In the three-input form any empty placeholder is accepted.
%   A vector of dimensions must contain distinct positive integers.
y=multi.reduce('max',x,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

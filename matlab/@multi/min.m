function y=min(x,varargin)
% MIN  Reduce real interval endpoints independently. Complex intervals are rejected.
%   min(x), min(x,y), min(x,[],dim) return values only.
%   Two inputs always compare elementwise, including an empty operand.
%   In the three-input form any empty placeholder is accepted.
%   A vector of dimensions must contain distinct positive integers.
y=multi.reduce('min',x,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

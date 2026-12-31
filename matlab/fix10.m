function y=fix10(x,digits)
% FIX10  Truncate each component toward zero in base 10.
%   fix10(x,digits) takes a scalar or matching array of significant digit counts.
%   Counts must be real full double integers from 0 to 1e6.
%   Interval outputs enclose all truncated values.
y=multi.truncateValue('fix10',x,digits);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

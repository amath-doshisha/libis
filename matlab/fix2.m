function y=fix2(x,digits)
% FIX2  Truncate each component toward zero in base 2.
%   fix2(x,digits) takes a scalar or matching array of significant digit counts.
%   Counts must be real full double integers from 0 to 1e6.
%   Interval outputs enclose all truncated values.
y=multi.truncateValue('fix2',x,digits);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

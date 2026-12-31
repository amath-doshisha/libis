function [B,digits]=imulti_fix10(A)
% IMULTI_FIX10  Common significant prefix in base 10.
%   [B,digits]=imulti_fix10(A) returns a point approximation, not bounds.
%   Each component needs a common leading digit across its endpoints.
%   For complex intervals digits is the smaller of the two component counts.
[B,digits]=multi.commonPrefix(A,10);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

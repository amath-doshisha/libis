function y=multi_cast(x,t)
% MULTI_CAST  Convert explicitly. Only d and z return native double arrays.
%   multi_cast(x,t) follows multi.from conversion and projection rules.
%   Single inputs are converted to double first.
if isa(x,'single'), x=double(x); end
y=multi.from(x,t);
if any(get_type(y)=='dz'), y=double(y); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

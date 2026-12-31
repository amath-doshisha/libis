function z=lt(x,y)
% LT  Apply lt after promotion and singleton expansion.
%   For intervals test upper(x) < lower(y). Complex storage is rejected.
z=multi.binary('lt',x,y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

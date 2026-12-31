function z=le(x,y)
% LE  Apply le after promotion and singleton expansion.
%   For intervals test upper(x) <= lower(y). Complex storage is rejected.
z=multi.binary('le',x,y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

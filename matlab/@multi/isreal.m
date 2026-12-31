function tf=isreal(x)
% ISREAL  True for real storage, including real intervals.
tf=any(get_type(x)=='drR');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

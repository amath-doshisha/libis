function tf=is_type_r2(x)
% IS_TYPE_R2  Test for stored type R.
tf=isa(x,'multi') && get_type(x)=='R';
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

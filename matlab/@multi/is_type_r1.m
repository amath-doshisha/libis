function tf=is_type_r1(x)
% IS_TYPE_R1  Test for stored type r.
tf=isa(x,'multi') && get_type(x)=='r';
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

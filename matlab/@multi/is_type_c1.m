function tf=is_type_c1(x)
% IS_TYPE_C1  Test for stored type c.
tf=isa(x,'multi') && get_type(x)=='c';
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

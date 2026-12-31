function tf=is_type_c2(x)
% IS_TYPE_C2  Test for stored type C.
tf=isa(x,'multi') && get_type(x)=='C';
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

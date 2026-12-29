assert(double(multi(2)+multi(3))==5)
assert(isequal(double(multi([1 2;3 4])*multi([1;1])),[3;7]))
v=imulti(2,8);
assert(double(imulti_mid(v))==5 && double(imulti_rad(v))==3)
clear v
disp('PROJECT_OK')

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

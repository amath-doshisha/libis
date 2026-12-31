function interval_basics()
% INTERVAL_BASICS Recover the endpoints of [2,8] from midpoint and radius.
% All values in this example are exactly representable as doubles.
box=imulti(2-3i,8+1i);
assert(get_type(box)=='C' && double(imulti_mid(box))==5-1i);
assert(double(imulti_rad(box))==3+2i);
a = imulti(2, 8);
center = double(imulti_mid(a));
radius = double(imulti_rad(a));
fprintf('midpoint = %g, radius = %g\n', center, radius);
assert(center == 5 && radius == 3);
assert(isequal([center - radius, center + radius], [2, 8]));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function y=double(x)
% DOUBLE  Extract a double array. Interval widths are lost.
if isa(x.data,'double')
    y=x.data;
else
    y=multi_mex('get_d',get_default_prec(),get_default_round_mode(),x.data);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

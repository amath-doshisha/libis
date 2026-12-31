function plot(varargin)
% PLOT  Plot points in double precision. Select an endpoint or midpoint for intervals.
for k=1:nargin
    x=varargin{k};
    if isa(x,'multi')
        if any(get_type(x)=='RC')
            error('libis:multi:lossy','Choose imulti_mid or an endpoint before plotting.');
        end
        varargin{k}=double(x);
    end
end
plot(varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

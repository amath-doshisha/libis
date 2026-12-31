function y=cat(dim,varargin)
% CAT  Concatenate arrays along dim after common type promotion.
y=multi.join(dim,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

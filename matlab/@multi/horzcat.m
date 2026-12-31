function out=horzcat(varargin)
% HORZCAT  Concatenate after choosing a common type across all inputs.
out=multi.join(2,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

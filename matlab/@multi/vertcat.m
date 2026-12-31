function out=vertcat(varargin)
% VERTCAT  Concatenate after choosing a common type across all inputs.
out=multi.join(1,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

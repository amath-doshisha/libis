function varargout=size(x,varargin)
% SIZE  Query dimensions, combining trailing axes in the last output.
[varargout{1:max(1,nargout)}]=size(x.data,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

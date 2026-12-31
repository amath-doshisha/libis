function varargout=multi4(cmd,varargin)
% MULTI4  Forward up to 4 raw MEX outputs using the current precision.
%   Uses the default rounding mode and requests at least one MEX output.
%   [a,...]=multi4(cmd,args...) also respects the command output limit.
[varargout{1:max(1,nargout)}]=multi.forwardRaw(4,cmd,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

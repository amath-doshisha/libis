function varargout=multi2(cmd,varargin)
% MULTI2  Forward up to 2 raw MEX outputs using the current precision.
%   Uses the default rounding mode and requests at least one MEX output.
%   [a,...]=multi2(cmd,args...) also respects the command output limit.
[varargout{1:max(1,nargout)}]=multi.forwardRaw(2,cmd,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

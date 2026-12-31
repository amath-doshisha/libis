function varargout=multi3(cmd,varargin)
% MULTI3  Forward up to 3 raw MEX outputs using the current precision.
%   Uses the default rounding mode and requests at least one MEX output.
%   [a,...]=multi3(cmd,args...) also respects the command output limit.
[varargout{1:max(1,nargout)}]=multi.forwardRaw(3,cmd,varargin{:});
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

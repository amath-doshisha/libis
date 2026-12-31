function mode=get_auto_prec_mode()
% GET_AUTO_PREC_MODE  Return the logical flag, defaulting to false.
%   This compatibility flag does not select arithmetic precision.
global auto_prec_mode
if isempty(auto_prec_mode), auto_prec_mode=false; end
validateattributes(auto_prec_mode,{'logical'},{'scalar'});
mode=auto_prec_mode;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

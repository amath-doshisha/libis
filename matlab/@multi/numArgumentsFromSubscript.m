function n=numArgumentsFromSubscript(obj,s,context)
% NUMARGUMENTSFROMSUBSCRIPT  Parenthesis indexing returns one array.
%   Delegate a final method call to MATLAB to determine its output count.
if isscalar(s) && strcmp(s.type,'.') && (strcmp(s.subs,'data') || strcmp(s.subs,'emptyPrecision'))
    n=1;
elseif numel(s)>1 && strcmp(s(1).type,'()')
    n=numArgumentsFromSubscript(subsref(obj,s(1)),s(2:end),context);
elseif strcmp(s(1).type,'.') && ismethod(obj,s(1).subs)
    n=builtin('numArgumentsFromSubscript',obj,s,context);
else
    n=1;
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function varargout=subsref(x,s)
% SUBSREF  Preserve storage for a slice before evaluating chained references.
%   Oversized numeric and logical selections are rejected before slicing.
if isscalar(s) && strcmp(s.type,'.') && nargout==1 && strcmp(s.subs,'data')
    varargout={x.data};
elseif isscalar(s) && strcmp(s.type,'.') && nargout==1 && strcmp(s.subs,'emptyPrecision')
    varargout={x.emptyPrecision};
elseif strcmp(s(1).type,'()')
    subs=s(1).subs;
    if ~(numel(subs)==1 && isnumeric(subs{1}) && isscalar(subs{1}))
        multi.checkSelection(size(x.data),subs);
    end
    t=storageType(x);
    x.emptyPrecision=bits(x);
    x.data=subsref(x.data,s(1));
    multi.checkShape(size(x.data));
    x=multi.preserveComplex(x,t);
    if isscalar(s)
        varargout={x};
    else
        [varargout{1:nargout}]=subsref(x,s(2:end));
    end
else
    [varargout{1:nargout}]=builtin('subsref',x,s);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function t=get_type(x,y)
% GET_TYPE  Return the stored tag or the common type before arithmetic.
%   get_type(x)   get_type(x,y)   Tags are case sensitive.
%   One input must be multi or full double. With two inputs, either may
%   also be a character tag. Complex and interval properties both propagate.
tags='dzrcRC';
if nargin==1
    if isa(x,'multi')
        t=storageType(x);
    elseif isa(x,'double') && ~issparse(x)
        t=tags(1+~isreal(x));
    else
        error('libis:multi:type','Expected multi or full double.');
    end
    return
end
table=['dzrcRC';'zzccCC';'rcrcRC';'ccccCC';'RCRCRC';'CCCCCC'];
if ~ischar(x), x=get_type(x); end
if ~ischar(y), y=get_type(y); end
if ~isscalar(x) || ~isscalar(y) || ~any(tags==x) || ~any(tags==y)
    error('libis:multi:type','Invalid type tag.');
end
t=table(tags==x,tags==y);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

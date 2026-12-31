function z=mpower(x,n)
% MPOWER  Square matrix integer power by repeated squaring.
%   A scalar point base and scalar exponent use power. Otherwise the
%   exponent must be a real double integer with magnitude at most flintmax.
%   An interval base requires an exact double integer even for a 1-by-1 matrix.
if isscalar(x) && isscalar(n) && ~any(get_type(x)=='RC')
    z=power(x,n);
    return
end
if ~isa(n,'double') || ~isreal(n) || ~isscalar(n) || ~isfinite(n) || ...
        abs(n)>flintmax || n~=fix(n) || numel(size(x))~=2 || size(x,1)~=size(x,2)
    error('libis:multi:unsupported','Expected square base and an exact integer exponent.');
end
if n<0, x=inv(x); n=-n; end
z=multi.eye(size(x,1),'like',x);
while n>0
    if mod(n,2), z=z*x; end
    n=floor(n/2);
    if n>0, x=x*x; end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

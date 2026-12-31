function s=get_s(x,f,digits)
% GET_S  Format elements individually. Display text is not an enclosure.
%   get_s(x,f,digits) returns a cell array. Use e, f or g (default g)
%   and a nonnegative integer digit count (default 5).
if nargin<2, f='g'; end
if nargin<3, digits=5; end
if ~ischar(f) || ~isscalar(f) || ~any(f=='efg')
    error('libis:multi:format','Expected e, f or g.');
end
validateattributes(digits,{'double'},{'scalar','integer','nonnegative','<=',double(intmax('int32'))});
if isa(x.data,'double')
    fmt=['%.' int2str(digits) f];
    s=arrayfun(@(v) num2str(v,fmt),x.data,'UniformOutput',false);
else
    s=multi_mex('get_s',bits(x),get_default_round_mode(),x.data,f,digits);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

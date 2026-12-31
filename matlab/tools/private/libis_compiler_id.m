function id=libis_compiler_id(selection,expected)
% LIBIS_COMPILER_ID Require one selected C compiler and compare name and version.
%   id=libis_compiler_id(selection) captures a value before the build.
%   libis_compiler_id(selection,id) rejects a change before recording acceptance.
assert(isscalar(selection),'libis:compiler','Select a single C compiler with mex -setup C.');
% Accept character rows or scalar strings. Preserve significant whitespace.
id=struct();
for field={'Name','Version'}
    key=field{1};
    assert((isstruct(selection) && isfield(selection,key)) || ...
        (isobject(selection) && isprop(selection,key)), ...
        'libis:compiler','Missing compiler %s.',key);
    value=selection.(key);
    assert((ischar(value) && isrow(value)) || ...
        (isstring(value) && isscalar(value) && ~ismissing(value)), ...
        'libis:compiler','Expected one compiler %s.',key);
    value=char(value);
    assert(~isempty(strtrim(value)) && ~any(value==10 | value==13), ...
        'libis:compiler','Expected a nonblank, single-line compiler %s.',key);
    id.(lower(key))=value;
end
if nargin>1
    assert(isequal(id,expected),'libis:compiler','Selected C compiler changed during acceptance.');
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

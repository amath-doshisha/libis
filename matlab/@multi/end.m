function ind=end(x,k,n)
% END  Combine trailing dimensions only for the last subscript.
s=multi.indexShape(size(x.data),n);
ind=s(k);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

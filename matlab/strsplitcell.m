function c=strsplitcell(s)
% STRSPLITCELL  Split a textual matrix into a cell array of tokens.
if size(s,1)==1
    a=strsplit(s,';');
else
    a={};
    i=1;
    while i<=size(s,1)
        a{i}=s(i,:);
        i=i+1;
    end
end
c={};
i=1;
while i<=length(a)
    s=a{i};
    s=strtrim(s);
    if startsWith(s,'['), s=strtrim(s(2:end)); end
    if endsWith(s,']'), s=strtrim(s(1:end-1)); end
    if isempty(s)
        error('libis:multi:decimal','Expected a nonempty row.');
    end
    b=strsplit(s,{' ',','});
    j=1;
    while j<=length(b)
        c{i,j}=b{j};
        j=j+1;
    end
    i=i+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function s=num2str(x,opt)
% NUM2STR  Format with a digit count (default 6) or a format such as %.8g.
digits=6; f='g';
if nargin==2
    if isstring(opt) && isscalar(opt), opt=char(opt); end
    if ischar(opt)
        if ~isrow(opt) || isempty(regexp(opt,'^%(\.[0-9]+)?[efg]$','once'))
            error('libis:multi:format','Expected a single e, f or g format.');
        end
        f=opt(end);
        if numel(opt)>2, digits=str2double(opt(3:end-1)); end
    else
        digits=opt;
    end
end
s=strjoincell(get_s(x,f,digits),'  ');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

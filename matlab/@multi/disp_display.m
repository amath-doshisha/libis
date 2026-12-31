function disp_display(x,name)
% DISP_DISPLAY  Format an array with an optional variable name.
digits=get_format_digits();
if digits==0
    f='e';
    spc='  ';
    digits=3;
    if strcmp(get(0,'Format'),'long')
        spc='  ';
        digits=14;
    elseif strcmp(get(0,'Format'),'longE') || strcmp(get(0,'Format'),'longEng')
        spc='    ';
        digits=15;
    elseif strcmp(get(0,'Format'),'short')
        spc='   ';
        digits=3;
    elseif strcmp(get(0,'Format'),'shortE') || strcmp(get(0,'Format'),'shortEng')
        spc='   ';
        digits=4;
    end
else
    f='e';
    spc='  ';
end

if isempty(x.data)
    disp([get_type(x) ' [' char(strjoin(string(size(x.data)),' x ')) ']']);
    return
end
% Format each element in exponential notation.
c=get_s(x,f,digits);
% get size
S=size(c);
M=S(1);
N=S(2);
if length(S)>=3
    L=prod(S(3:end));
else
    L=1;
end
% Reshape trailing dimensions into pages.
c=reshape(c,[M,N*L]);
% output
if L<=1 && nargin>=2 && ~isempty(name)
    disp(' ');
    disp([name,' = '])
    disp(' ');
end
% loop for 3d-array
t=1;
while t<=L
    page=strjoincell(c(:,(t-1)*N+(1:N)),spc);
    s=[repmat(spc,M,1) page];
    % output column
    if L>=2
        index=[];
        p=t-1;
        r=3;
        while r<=length(S)
            index(r-2)=mod(p,S(r))+1;
            p=floor(p/S(r));
            r=r+1;
        end
        p=[',',num2str(index(1))];
        r=2;
        while r<=length(index)
            p=[p,',',num2str(index(r))];
            r=r+1;
        end
        disp(' ');
        if nargin>=2
            disp([name,'(:,:',p,') = '])
        else
            disp(['(:,:',p,') = '])
        end
        disp(' ');
    end
    disp(s);
    disp(' ');
    t=t+1;
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

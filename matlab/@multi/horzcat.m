function B=horzcat(varargin)
% HORZCAT 多倍長配列を水平方向に連結する。
% convert args to multi
i=1;
while i<=nargin
    if isa(varargin{i},'multi')
        varargin2{i}=varargin{i};
    else
        varargin2{i}=multi(varargin{i});
    end
    i=i+1;
end
% get max ndim of args
ndim=1;
i=1;
while i<=nargin
    k=length(size(varargin2{i}));
    if k>ndim
        ndim=k;
    end
    i=i+1;
end
% get all sizes of args
S=ones(nargin,ndim);
i=1;
while i<=nargin
    s=size(varargin2{i});
    k=length(s);
    S(i,1:k)=s;
    i=i+1;
end
% check sizes
c='r';
n=0;
i=1;
while i<=nargin
    n=n+S(i,2);
    c2=varargin2{i};
    c=get_type(c,c2);
    j=1;
    while j<=ndim
        if j~=2 && S(1,j)~=S(i,j)
            error('連結する配列の次元が一致しません。');
        end
        j=j+1;
    end
    i=i+1;
end
s=S(1,:);
s(2)=n;
% connect
B=zeros(s,'multi');
B=multi_cast(B,c);
j=1;
i=1;
while i<=nargin
    k=size(varargin2{i},2);
    B.data(:,j:(j+k-1),:)=multi_cast(varargin2{i},c).data(:,1:k,:);
    j=j+k;
    i=i+1;
end
%EOF

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

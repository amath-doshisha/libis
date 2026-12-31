function y=diag(x,k)
% DIAG ベクトルから対角行列を作るか、行列から対角成分を取り出す。
%   diag(x,k) は主対角を 0 とし、正の k は上側、負の k は下側を指定する。

if nargin<2
    k=0;
end

validateattributes(k,{'numeric'},{'scalar','real','integer','finite'});
k=double(k);
s=size(x);
if length(s)>=3
    error('最初の入力は 2 次元でなければなりません。');
end

t=get_type(x);
if any(t=='dz')
    y=multi.nativeResult(x,diag(x.data,k),t);
    return
end
% Column-major offset of the first diagonal element.
row=max(-k,0);
col=max(k,0);
if s(1)==1 || s(2)==1
    n=length(x);
    m=n+abs(k);
    y=multi.zeros(m,m,'like',x);
    if n>0
        first=1+row+m*col;
        y.data(first+(0:n-1)*(m+1))=x.data(:);
    end
else
    m=s(1);
    n=max(0,min(m-row,s(2)-col));
    % Keep the like prototype's precision without filling a temporary column.
    y=multi.from(0,t,'Precision',bits(x));
    if n==0
        y.data=reshape(x.data([]),0,1);
    else
        first=1+row+m*col;
        y.data=reshape(x.data(first+(0:n-1)*(m+1)),[],1);
    end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

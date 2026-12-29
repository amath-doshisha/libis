% z=sum(x)
function B=sum(A,dims)
cmd='sum';
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% dimensions
dim0=size(A);
ndim=length(dim0);
n0=prod(dim0);
% operatoin with one argument
mode=0;
if nargin==2 && ischar(dims) && strcmp(dims,'all')
    mode=1;
    dims=1:ndim;
elseif nargin==2
    mode=1;
end
% switch
if n0<=1
    % if A is scalar
    B=A;
else
    % if searhing mode
    if mode==0
        I=find(dim0>1);
        if isempty(I)
            dims=ndim;
        else
            dims=[I(1)];
        end
    end
    for d=dims
        % if A is not scalar
        dim1=dim0;
        dim1(d)=1;
        % allocate
        n1=prod(dim1);
        B=zeros(dim1,'multi');
        B=multi_cast(B,get_type(A));
        % loop
        i=1;
        while i<=n1
            % index
            k=index_to_ith(ith_to_index(i,dim1),dim0);
            l=prod(dim0(1:(min(d)-1)));
            m=k+dim0(min(d))*l-1;
            I=k:l:m;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % operation
            B.data(i)=multi(cmd,A.data(I)).data;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % next
            i=i+1;
        end
        % next
        A=B;
        dim0=size(A);
        ndim=length(dim0);
        n0=prod(dim0);
    end
end
% done

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function y=pagemtimes(x,b,varargin)
% PAGEMTIMES  Multiply the matrices on axes 1 and 2, expanding singleton page axes.
%   pagemtimes(A,B) or pagemtimes(A,opA,B,opB). Operations are 'none',
%   'transpose' or 'ctranspose'. Matrix inner dimensions must match.
%   Zero inner dimensions yield typed zeros. Intervals use verified bounds.
if nargin==4
    opA=b; b=varargin{1}; opB=varargin{2};
elseif nargin==2
    opA='none'; opB='none';
else
    error('libis:multi:option','Expected two operands or two operand/operation pairs.');
end
operands={x,b}; ops={opA,opB};
for k=1:2
    switch ops{k}
        case 'none'
        case 'transpose'
            operands{k}=pagetranspose(operands{k});
        case 'ctranspose'
            operands{k}=pagectranspose(operands{k});
        otherwise
            error('libis:multi:option','Invalid page operation.');
    end
end
x=operands{1}; b=operands{2};
sa=size(x); sb=size(b);
if sa(2)~=sb(1)
    error('libis:multi:shape','Incompatible inner dimensions.');
end
[ok,pages,pa,pb]=query_compatible_dims([sa(3:end) 1],[sb(3:end) 1]);
if ~ok, error('libis:multi:shape','Incompatible page dimensions.'); end
shape=[sa(1) sb(2) pages];
multi.checkShape(shape);
[a,b,t,p]=multi.align(x,b);
if any(t=='dz')
    multi.requireNearest();
    % The operands and result shape have already passed preflight.
    y=a;
    y.data=pagemtimes(a.data,b.data);
    y.emptyPrecision=p;
    y=multi.preserveComplex(y,t);
    return
end
if any(shape==0) || sa(2)==0
    y=multi.zeros(shape,'Type',t,'Precision',p);
    return
end
% Every page is assigned before the result is exposed.
get_default_round_mode();
y=a;
y.emptyPrecision=p;
left=a; right=b;
prevI=0; prevJ=0;
expanded=~isequal(pa,pb);
oneLeft=all(pa==1); oneRight=all(pb==1);
count=prod(pages);
% Zero marks an unvisited page. Keep at most 256 entries per operand.
cacheLeft=expanded && ~oneLeft && ~oneRight && prod(pa)<=256 && prod(pa)<count;
cacheRight=expanded && ~oneLeft && ~oneRight && prod(pb)<=256 && prod(pb)<count;
if cacheLeft, leftBits=zeros(1,prod(pa)); end
if cacheRight, rightBits=zeros(1,prod(pb)); end
for k=1:count
    if ~expanded
        i=k; j=k;
    elseif oneLeft
        i=1; j=k;
    elseif oneRight
        i=k; j=1;
    else
        % Keep the precision cache across batches of page offsets.
        pos=mod(k-1,8192)+1;
        if pos==1
            [ia,ib]=multi.broadcastIndex(k-1:min(count,k+8191)-1,pages,pa,pb);
        end
        i=ia(pos); j=ib(pos);
    end
    left.data=a.data(:,:,i);
    right.data=b.data(:,:,j);
    if isscalar(left.data) || isscalar(right.data)
        product=left*right;
    else
        % Per-page precision may differ from the allocation precision.
        if expanded
            % Small repeated inputs retain per-page precision across batches.
            if i~=prevI
                if cacheLeft && leftBits(i)>0
                    lp=leftBits(i);
                else
                    lp=bits(left);
                    if cacheLeft, leftBits(i)=lp; end
                end
                prevI=i;
            end
            if j~=prevJ
                if cacheRight && rightBits(j)>0
                    rp=rightBits(j);
                else
                    rp=bits(right);
                    if cacheRight, rightBits(j)=rp; end
                end
                prevJ=j;
            end
            pagePrec=max([get_default_prec(),lp,rp]);
        else
            pagePrec=multi.pairPrecision(left,right);
        end
        product=multi.matrixAligned(left,right,pagePrec,t);
    end
    if k==1
        raw=product.data;
        if count>1, raw(sa(1),sb(2),count)=raw(end); end
    else
        raw(:,:,k)=product.data;
    end
end
y.data=reshape(raw,shape);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

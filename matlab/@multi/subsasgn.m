function x=subsasgn(x,s,value)
% SUBSASGN  Promote the whole array before assignment and fill gaps with typed zeros.
%   Assign [] (0-by-0 double) to delete. Only single-level () assignment is supported.
%   Linear growth preserves vector orientation. MATLAB rejects linear
%   growth of nonempty matrices with multiple rows and columns.
if ~strcmp(s(1).type,'()')
    error('libis:multi:readonly','Use indexed assignment or multi.from.');
end
if ~isscalar(s)
    error('libis:multi:unsupported','Nested assignment is not supported.');
end
if isa(value,'double') && isequal(size(value),[0 0])
    t=get_type(x);
    x.emptyPrecision=bits(x);
    x.data=subsasgn(x.data,s,[]);
else
    % Fold trailing axes exactly once when fewer subscripts are supplied.
    n=numel(s.subs);
    original=size(x.data);
    shape=multi.indexShape(original,n);
    % For an empty colon axis infer its extent from the RHS and the
    % selected lengths of other axes. Leave ambiguous cases to MATLAB.
    unknown=[];
    selected=1;
    for k=1:n
        sub=s.subs{k};
        [count,kind]=multi.indexCount(sub,shape(k));
        if strcmp(kind,'colon') && shape(k)==0
            unknown(end+1)=k;
        elseif ~isempty(count)
            selected=selected*count;
            if strcmp(kind,'numeric') && isreal(sub) && count>0
                last=double(max(sub(:)));
                if n==1 && numel(original)==2 && last>shape(1)
                    if all(original>1) && last<=double(intmax('int32'))
                        % MATLAB cannot grow a matrix by linear indexing.
                        % Keep the original extent and let MATLAB diagnose
                        % invalid indices or ambiguous resizing itself.
                        shape=original;
                    elseif original(2)==1 && original(1)~=1
                        shape=[last 1];
                    else
                        shape=[1 last];
                    end
                else
                    shape(k)=max(shape(k),last);
                end
            end
        end
    end
    if ~isempty(unknown) && selected>0
        count=numel(value);
        if count==1 || mod(count,selected)==0
            shape(unknown)=1;
            shape(unknown(end))=max(1,count/selected);
        end
    end
    multi.checkShape(shape);
    [x,b,t]=multi.align(x,value);
    raw=subsasgn(x.data,s,b.data);
    grown=size(raw);
    multi.checkShape(grown);
    % A successful single linear append fills the only new slot.
    if isstruct(raw) && numel(raw)>numel(x.data) && ...
            ~(n==1 && isnumeric(sub) && isscalar(sub) && numel(raw)==numel(x.data)+1)
        names=fieldnames(raw);
        % Earlier axes must retain their strides, or old and new
        % records may interleave in column-major order.
        last=find(original>1,1,'last');
        start=0;
        if ~isempty(last) && last<=numel(grown) && ...
                isequal(original(1:last-1),grown(1:last-1)) && grown(last)>=original(last)
            start=numel(x.data);
        end
        % Fill only the gaps in the current block. Keep the original
        % operands until the first gap determines the common precision.
        haveZero=false;
        for first=start+1:8192:numel(raw)
            range=first:min(first+8191,numel(raw));
            gaps=cellfun('isempty',{raw(range).(names{1})});
            if ~any(gaps), continue; end
            if ~haveZero
                p=multi.pairPrecision(x,b);
                zero=multi.zeros(1,'Type',t,'Precision',p);
                haveZero=true;
            end
            raw(range(gaps))=zero.data;
        end
    end
    x.data=raw;
end
x=multi.preserveComplex(x,t);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

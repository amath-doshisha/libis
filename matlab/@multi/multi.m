classdef multi
    % MULTI  Multiple precision, double and interval arrays.
    %   Use multi.zeros([0 n],'Type',t) for a typed empty array instead of multi.empty.
    %   multi() creates an empty r matrix. Numeric and logical inputs pass
    %   through double before conversion to multiple precision. Character
    %   matrices are tokenized by strsplitcell.
    %   multi(x) copies a multi array without rounding.
    %   zeros, ones, eye, rand, nan and inf accept (sz,'like',x).
    %   This retains the tag and precision. Intervals reject nan and inf.
    %   N-D arrays use column-major indexing and implicit expansion.
    %   Use pagemtimes, pagetranspose and pagectranspose for matrix pages.
    %   multi.from(x,t) selects d,z,r,c,R or C explicitly.
    properties (SetAccess=private)
        emptyPrecision
    end
    properties(SetAccess=private,GetAccess=public)
        data;
    end
    methods
        function obj=multi(cmd,varargin)
            obj.emptyPrecision=get_default_prec();
            if nargin==0
                obj.data=multi_mex('set_zeros',obj.emptyPrecision,double(get_default_round_mode()),'r',0,0);
            elseif nargin==2 && isa(cmd,'char') && strcmp(cmd,'empty') && isa(varargin{1},'char')
                if isscalar(varargin{1}) && varargin{1}=='d'
                    get_default_round_mode();
                    obj.data=[];
                else
                    obj.data=multi_mex('set_zeros',obj.emptyPrecision,double(get_default_round_mode()),varargin{1},0,0);
                end
            elseif nargin==1 && isstruct(cmd)
                multi_mex('get_prec',obj.emptyPrecision,0,cmd);
                obj.data=cmd;
            elseif nargin==1 && isa(cmd,'multi')
                obj=cmd;
            elseif nargin==1 && isa(cmd,'double')
                obj.data=multi_mex('get_multi',obj.emptyPrecision,double(get_default_round_mode()),cmd);
            elseif nargin==1 && (isnumeric(cmd) || islogical(cmd))
                obj.data=multi_mex('get_multi',obj.emptyPrecision,double(get_default_round_mode()),double(cmd));
            elseif nargin==1 && isa(cmd,'cell')
                obj.data=multi_mex('get_multi',obj.emptyPrecision,double(get_default_round_mode()),cmd);
            elseif nargin==1 && isa(cmd,'char')
                obj.data=multi_mex('get_multi',obj.emptyPrecision,double(get_default_round_mode()),strsplitcell(cmd));
            else
                obj.data=multi_mex(cmd,obj.emptyPrecision,double(get_default_round_mode()),varargin{1:end});
            end
        end
    end
    
    methods (Hidden)
        function a=zerosLike(x,varargin)
            % ZEROSLIKE  Preserve the prototype tag and precision for zeros(...,'like',x).
            a=multi.create('zeros',varargin{:},'like',x);
        end
        function a=onesLike(x,varargin)
            % ONESLIKE  Preserve the prototype tag and precision for ones(...,'like',x).
            a=multi.create('ones',varargin{:},'like',x);
        end
        function a=eyeLike(x,varargin)
            % EYELIKE  Preserve the prototype tag and precision for eye(...,'like',x).
            a=multi.create('eye',varargin{:},'like',x);
        end
        function a=randLike(x,varargin)
            % RANDLIKE  Preserve the prototype tag and precision for rand(...,'like',x).
            a=multi.create('rand',varargin{:},'like',x);
        end
        function a=nanLike(x,varargin)
            % NANLIKE  Preserve the prototype tag and precision for nan(...,'like',x).
            a=multi.create('nan',varargin{:},'like',x);
        end
        function a=infLike(x,varargin)
            % INFLIKE  Preserve the prototype tag and precision for inf(...,'like',x).
            a=multi.create('inf',varargin{:},'like',x);
        end
        function y=intervalImage(x,op)
            % Use distance identities to avoid cancellation at branch points.
            a=real(x); b=imag(x);
            realInput=isreal(x);
            if strcmp(op,'angle'), y=enclose(x,op); return; end
            if realInput
                switch op
                    case {'sqrt','log','log2','log10'}
                        direct=all(imulti0(x)>=0,'all');
                    case {'asin','acos','atanh'}
                        direct=all(imulti0(x)>=-1 & imulti1(x)<=1,'all');
                    case 'acosh'
                        direct=all(imulti0(x)>=1,'all');
                    otherwise
                        direct=true;
                end
                if direct, y=enclose(x,op); return; end
            end
            switch op
                case 'sqrt'
                    if realInput
                        y=complex(sqrt(max(a,0)),sqrt(max(-a,0)));
                    else
                        r=abs(x);
                        u=sqrt(max((r+a)./2,0));
                        v=sqrt(max((r-a)./2,0));
                        y=complex(u,multi.signedRange(v,b,1));
                    end
                case 'log'
                    y=complex(log(abs(x)),angle(x));
                case {'log2','log10'}
                    base=multi.from(str2double(op(4:end)),'R','Precision',bits(x));
                    w=log(x); d=log(base);
                    y=complex(real(w)./d,imag(w)./d);
                case 'exp'
                    y=complex(exp(a).*cos(b),exp(a).*sin(b));
                case 'sin'
                    y=complex(sin(a).*cosh(b),cos(a).*sinh(b));
                case 'cos'
                    y=complex(cos(a).*cosh(b),-sin(a).*sinh(b));
                case 'sinh'
                    y=complex(sinh(a).*cos(b),cosh(a).*sin(b));
                case 'cosh'
                    y=complex(cosh(a).*cos(b),sinh(a).*sin(b));
                case 'tan'
                    den=enclose(abs(cos(a)),'pow',2)+enclose(abs(sinh(b)),'pow',2);
                    y=complex((sin(a).*cos(a))./den,(sinh(b).*cosh(b))./den);
                case 'tanh'
                    w=tan(complex(-b,a));
                    y=complex(imag(w),-real(w));
                case {'asin','acos','acosh'}
                    alpha=max((abs(x+1)+abs(x-1))./2,1);
                    beta=max(-1,min(1,a./alpha));
                    h=acosh(alpha);
                    if strcmp(op,'acosh')
                        y=complex(h,multi.signedRange(acos(beta),b,1));
                    else
                        % For exact real arguments outside [-1,1], MATLAB
                        % selects an imaginary part opposite to sign(real(x)).
                        v=multi.signedRange(h,b,-a);
                        if strcmp(op,'asin'), y=complex(asin(beta),v);
                        else, y=complex(acos(beta),-v); end
                    end
                case 'asinh'
                    w=asin(complex(-b,a));
                    y=complex(imag(w),-real(w));
                case 'atanh'
                    u=log(1+x); v=log(1-x);
                    re=(real(u)-real(v))./2;
                    im=(imag(u)-imag(v))./2;
                    % Include the selected axial value on a branch cut.
                    onCut=imulti0(b)<=0 & imulti1(b)>=0 & imulti0(abs(a))>1;
                    if any(onCut,'all')
                        halfpi=angle(multi.from(-1,'R','Precision',bits(x)))./2;
                        axis=multi.signedRange(halfpi+multi.zeros(size(a),'like',a),a,1);
                        lo=imulti0(im); hi=imulti1(im);
                        lower=min(lo,imulti0(axis)); upper=max(hi,imulti1(axis));
                        lo.data(onCut)=lower.data(onCut); hi.data(onCut)=upper.data(onCut);
                        im=imulti(lo,hi);
                    end
                    y=complex(re,im);
                case 'atan'
                    w=atanh(complex(-b,a));
                    y=complex(imag(w),-real(w));
                otherwise
                    error('libis:multi:unsupported','Unknown interval operation.');
            end
        end
        function y=enclose(x,op,n)
            if nargin<3, n=0; end
            y=x;
            y.data=multi_mex('enclose',max(bits(x),get_default_prec()),0,x.data,op,n);
        end
        function t=storageType(x)
            if isa(x.data,'double')
                if isreal(x.data), t='d'; else, t='z'; end
            else
                names=fieldnames(x.data);
                t=names{1}(1);
            end
        end
        function p=bits(x)
            if isa(x.data,'double')
                p=53;
            elseif isempty(x.data)
                p=x.emptyPrecision;
            else
                p=multi_mex('max_prec',get_default_prec(),0,x.data);
            end
        end
    end
    methods (Static)
        function y=from(x,t,varargin)
            % FROM  Select a storage type without an implicit projection.
            %   y=multi.from(x,t)   y=multi.from(x,t,'Precision',bits)
            %   Targets d,z store doubles, r,c store points and R,C store intervals.
            %   Only r,c,R,C accept a precision or a real decimal text scalar.
            %   Select a component before converting complex to real and an
            %   endpoint or midpoint before converting an interval to a point.
            if isstring(t) && isscalar(t) && ~ismissing(t), t=char(t); end
            if ~ischar(t) || ~isscalar(t) || ~any(t=='dzrcRC')
                error('libis:multi:type','Expected d,z,r,c,R or C.');
            end
            defaultBits=get_default_prec();
            p=defaultBits;
            if ~isempty(varargin)
                if numel(varargin)~=2 || ~isequal(varargin{1},'Precision') || any(t=='dz')
                    error('libis:multi:option','Invalid precision option.');
                end
                validateattributes(varargin{2},{'numeric'},{'scalar','integer','>=',2,'<=',double(intmax('int32'))});
                p=double(varargin{2});
            end
            if isstring(x) && isscalar(x) && ~ismissing(x), x=char(x); end
            if ischar(x)
                if ~isrow(x) || isempty(regexp(x,'^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$','once')) || any(t=='dz')
                    error('libis:multi:decimal','Expected a decimal scalar and r,c,R or C.');
                end
                if p==defaultBits
                    y=multi('get',x,t);
                    return
                end
                y=multi('empty','d');
                y.data=multi_mex('get',p,get_default_round_mode(),x,t);
                y.emptyPrecision=p;
                return
            end
            src=get_type(x);
            stored=isa(x,'multi');
            if stored, multi.checkShape(size(x.data)); else, multi.checkShape(size(x)); end
            if any(src=='zcC') && any(t=='drR') || any(src=='RC') && ~any(t=='RC')
                error('libis:multi:lossy','Select real or an interval endpoint or midpoint explicitly.');
            end
            if stored
                if src==t && isempty(varargin), y=x; return; end
                if isempty(varargin), p=max(p,bits(x)); end
                v=x.data;
            else
                if isempty(varargin), p=max(p,53); end
                v=x;
            end
            if any(t=='RC') && ~all(isfinite(x),'all')
                error('libis:multi:domain','Expected finite interval bounds.');
            end
            % Reuse the value shell, or construct the requested record directly.
            if stored
                y=x;
                if isa(v,'double') && any(t=='dz')
                    get_default_round_mode();
                    y.data=v;
                elseif any(t=='dz') && any(src=='rc')
                    % Check both components while the MEX still owns the input.
                    [y.data,ok]=multi_mex('get',p,get_default_round_mode(),v,t);
                    if ~ok
                        error('libis:multi:range','Double conversion overflow or underflow.');
                    end
                else
                    y.data=multi_mex('get',p,get_default_round_mode(),v,t);
                end
            elseif any(t=='dz')
                y=multi('empty','d');
                y.data=v;
            elseif p==defaultBits
                y=multi('get',v,t);
            else
                y=multi('empty','d');
                y.data=multi_mex('get',p,get_default_round_mode(),v,t);
            end
            y=multi.preserveComplex(y,t);
            y.emptyPrecision=p;
        end
    end
    methods (Static, Hidden)
        function checkShape(dims)
            % CHECKSHAPE  Check each axis and leading product before allocation.
            limit=double(intmax('int32'));
            if ~isreal(dims) || any(~isfinite(dims) | dims<0 | dims~=fix(dims) | dims>limit) ...
                    || any(cumprod(double(dims))>limit)
                error('libis:multi:shape','Dimensions exceed the supported array layout.');
            end
        end
        function [dim,ld]=indexLayout(dim)
            % Column-major cumulative products, exact up to flintmax.
            validateattributes(dim,{'double'},{'vector','integer','positive','finite'});
            dim=dim(:).';
            ld=cumprod(dim);
            if ld(end)>flintmax, error('libis:multi:shape','Dimension product is too large.'); end
        end
        function varargout=forwardRaw(limit,cmd,varargin)
            n=max(1,nargout);
            if n>limit, error('libis:multi:outputs','Too many outputs.'); end
            [varargout{1:n}]=multi_mex(cmd,get_default_prec(),double(get_default_round_mode()),varargin{:});
        end
        function y=truncateValue(cmd,x,digits)
            if ~isa(digits,'double') || ~isreal(digits) || issparse(digits) || ...
                    ~(isscalar(digits) || isequal(size(x),size(digits)))
                error('libis:multi:digits','Expected scalar or equally shaped counts.');
            end
            native=isa(x,'double');
            t=get_type(x);
            if any(t=='dz')
                targets='rc';
                x=multi.from(x,targets(1+(t=='z')),'Precision',53);
            end
            y=multi(cmd,x.data,digits);
            if any(t=='dz'), y=multi.from(y,t); end
            if native, y=double(y); end
        end
        function [B,digits]=commonPrefix(A,base)
            A=imulti(A);
            digits=multi_mex('common_digits',get_default_prec(),0,A.data,base);
            B=feval(['fix' num2str(base)],imulti0(A),digits);
        end
        function requireNearest()
            if get_default_round_mode()~=0
                error('libis:multi:unsupported','Directed rounding requires multiple precision.');
            end
        end
        function y=reduce(op,x,varargin)
            % A second operand, even empty, participates in expansion.
            % Only the three-input form has an empty dimension placeholder.
            pair=numel(varargin)==1;
            if numel(varargin)>2
                error('libis:multi:shape','Too many inputs.');
            elseif numel(varargin)==2
                if ~isempty(varargin{1}), error('libis:multi:shape','Expected [].'); end
                varargin{1}=[];
                s=size(x);
                varargin{2}=multi.reductionDims(s,varargin{2});
            end
            if pair
                [sz,sa,sb,same]=multi.binaryShape(x,varargin{1});
                [x,v,t,p]=multi.align(x,varargin{1});
                varargin={v};
            else
                t=get_type(x);
                % A typed empty placeholder can dispatch a double first input.
                if ~isa(x,'multi'), x=multi.from(x,t); end
                p=max(bits(x),get_default_prec());
            end
            if t=='C', error('libis:multi:unsupported','Complex intervals are unordered.'); end
            if ~pair && ~isempty(varargin) && isempty(varargin{2})
                y=multi.from(x,t);
                return
            end
            if t=='R'
                low=varargin; high=varargin;
                if pair, low={imulti0(v)}; high={imulti1(v)}; end
                y=imulti(feval(op,imulti0(x),low{:}),feval(op,imulti1(x),high{:}));
            elseif any(t=='dz')
                if pair, varargin={v.data}; end
                raw=feval(op,x.data,varargin{:});
                if isa(raw,'double') && ~issparse(raw) && (t=='z' || isreal(raw))
                    y=multi.nativeResult(x,raw,t);
                else
                    % Hidden callers can supply operations other than min and max.
                    y=multi.from(raw,t);
                end
            elseif pair
                y=multi.binaryAligned(op,x,v,t,p,sz,sa,sb,same);
            else
                if isempty(varargin)
                    s=size(x);
                    dims=find(s~=1,1);
                else
                    dims=varargin{2};
                end
                % A singleton (or absent) axis needs neither packing nor allocation.
                if isempty(dims) || (isscalar(dims) && (dims>numel(s) || s(dims)<=1))
                    y=x;
                    return
                end
                y=multi.sumAlong(x,s,dims,t,op,p);
            end
        end
        function [a,b,t,p]=align(x,y)
            [t,left,right]=multi.pairTags(x,y);
            [a,b]=multi.convertPair(x,y,t,left,right);
            % Indexed overwrites need no working precision.
            if nargout>=4, p=multi.pairPrecision(a,b); end
        end
        function z=binary(op,x,y)
            [sz,sa,sb,same]=multi.binaryShape(x,y);
            % binaryShape already validated both operands and the result.
            if isa(x,'multi') && isa(y,'multi')
                tx=storageType(x); ty=storageType(y);
                a=x; b=y; t=tx;
                if tx==ty && any(t=='rc') && ~isempty(a.data) && ~isempty(b.data) && ...
                        (same || ((isscalar(a.data) || isscalar(b.data)) && ...
                        max(numel(a.data),numel(b.data))<=8192))
                    switch op
                        case 'plus', mode=0;
                        case 'times', mode=1;
                        case 'minus', mode=2;
                        case 'rdivide', mode=3;
                        otherwise, mode=-1;
                    end
                    if mode>=0
                        if ~same, mode=mode+4; end
                        z=a;
                        z.data=multi_mex('auto_pair',get_default_prec(),get_default_round_mode(),a.data,b.data,mode);
                        return
                    end
                end
                if tx~=ty
                    t=get_type(tx,ty);
                    if tx~=t, a=multi.from(x,t); end
                    if ty~=t, b=multi.from(y,t); end
                end
                % Stored point comparisons read full input precision.
                if (any(t=='RC') || (same && tx==ty && ~isempty(a.data) && ...
                        (t=='r' || (t=='c' && strcmp(op,'eq'))))) && ...
                        any(strcmp(op,{'eq','lt','le'}))
                    p=get_default_prec();
                else
                    p=multi.pairPrecision(a,b);
                end
            else
                [a,b,t,p]=multi.align(x,y);
            end
            z=multi.binaryAligned(op,a,b,t,p,sz,sa,sb,same);
        end
        function tf=containsZero(x)
            if isa(x,'multi') && ~isempty(x.data) && any(storageType(x)=='RC')
                tf=multi_mex('contains_zero',get_default_prec(),get_default_round_mode(),x.data);
                return
            end
            lo=imulti0(x); hi=imulti1(x);
            tf=real(lo)<=0 & real(hi)>=0;
            if ~isreal(x), tf=tf & imag(lo)<=0 & imag(hi)>=0; end
        end
        function tf=truth(x)
            [tf,zero]=multi.truthMasks(x);
            if ~isempty(zero) && any(tf & zero,'all')
                error('libis:multi:domain','Interval truth value is indeterminate.');
            end
        end
        function out=join(dim,varargin)
            validateattributes(dim,{'numeric'},{'scalar','positive','integer','finite','real'});
            dim=double(dim);
            width=0;
            shape=[];
            for k=1:numel(varargin)
                item=varargin{k};
                stored=isa(item,'multi');
                if stored, current=size(item.data); else, current=size(item); end
                if isequal(current,[0 0]), continue; end
                if stored || (isa(item,'double') && ~issparse(item))
                    if dim<=numel(current), width=width+current(dim); else, width=width+1; end
                else
                    width=width+size(item,dim);
                end
                if dim<=numel(current), current(dim)=1; end
                if isempty(shape)
                    shape=current;
                else
                    n=max(numel(shape),numel(current));
                    shape(end+1:n)=1; current(end+1:n)=1;
                    if ~isequal(shape,current)
                        error('MATLAB:catenate:dimensionMismatch','Incompatible non-concatenation dimensions.');
                    end
                end
            end
            if ~isempty(shape)
                % Missing intermediate axes are singleton; avoid allocating them.
                shape(min(dim,end+1))=width;
                multi.checkShape(shape);
            end
            % Resolve tags after dimension checks, before converting any input.
            tags=repmat(' ',1,numel(varargin));
            t=get_type(varargin{1});
            tags(1)=t;
            for k=2:numel(varargin)
                item=varargin{k};
                if isa(item,'multi')
                    tags(k)=get_type(item);
                    if t~=tags(k), t=get_type(t,tags(k)); end
                else
                    t=get_type(t,item);
                end
            end
            payload=cell(size(varargin));
            for k=1:numel(varargin)
                a=varargin{k};
                if tags(k)==t && isa(a,'multi')
                    % Same validation as from's identity return.
                    get_default_prec();
                    multi.checkShape(size(a.data));
                else
                    a=multi.from(a,t);
                end
                payload{k}=a.data;
                % Retain the first maximum, including typed empty inputs.
                precision=bits(a);
                if k==1 || precision>best
                    out=a;
                    best=precision;
                end
            end
            out.emptyPrecision=best;
            out.data=cat(dim,payload{:});
            out=multi.preserveComplex(out,t);
        end
    end
    methods (Static, Access=private)
        function [possible,zero]=truthMasks(x)
            % A nonempty zero mask signals an interval operand.
            zero=[];
            if isa(x,'multi') && ~isempty(x.data)
                if isa(x.data,'double') && ~issparse(x.data)
                    multi.checkShape(size(x.data));
                    get_default_prec();
                    get_default_round_mode();
                    possible=x.data~=0;
                    return
                elseif any(storageType(x)=='RC')
                    multi.checkShape(size(x.data));
                    [zero,possible]=multi_mex('contains_zero',get_default_prec(),get_default_round_mode(),x.data);
                    return
                end
            end
            possible=x~=0;
        end
        function p=pairPrecision(a,b)
            % Call only after promotion, when the operation needs precision.
            p=get_default_prec();
            if isstruct(a.data) && isstruct(b.data) && ~isempty(a.data) && ~isempty(b.data)
                % Both full scans share the already validated default.
                p=max([p,multi_mex('max_prec',p,0,a.data),multi_mex('max_prec',p,0,b.data)]);
            else
                p=max([p,bits(a),bits(b)]);
            end
        end
        function shape=indexShape(shape,n)
            % MATLAB folds trailing axes into the final supplied subscript.
            if n>0 && n<numel(shape)
                shape=[shape(1:n-1) prod(shape(n:end))];
            else
                shape(end+1:n)=1;
            end
        end
        function [count,kind]=indexCount(sub,extent)
            % Count selected elements, not the destination extent after growth.
            if isnumeric(sub)
                count=numel(sub); kind='numeric';
            elseif islogical(sub)
                count=nnz(sub); kind='logical';
            elseif ischar(sub) && isequal(sub,':')
                count=extent; kind='colon';
            else
                count=[]; kind='other';
            end
        end
        function checkSelection(shape,subs)
            % MATLAB decides vector orientation and reports invalid indices.
            n=numel(subs);
            if n==0, return; end
            extent=multi.indexShape(shape,n);
            selected=extent;
            for k=1:n
                [count,kind]=multi.indexCount(subs{k},extent(k));
                if isempty(count), return; end
                selected(k)=count;
            end
            if n==1 && strcmp(kind,'numeric') && ...
                    ~(numel(shape)==2 && any(shape==1) && isvector(subs{1}))
                % Even an empty numeric index can have an oversized axis.
                selected=size(subs{1});
            end
            try
                multi.checkShape(selected);
            catch err
                % Only on overflow, preserve native index errors without
                % allocating a validation mask as large as the subscript.
                for k=1:n
                    v=subs{k};
                    if ~isreal(v), return; end
                    first=1;
                    if islogical(v)
                        first=extent(k)+1;
                    elseif ~isnumeric(v)
                        continue
                    end
                    while first<=numel(v)
                        last=min(first+8191,numel(v));
                        part=v(first:last);
                        if islogical(v)
                            if any(part(:)), return; end
                        elseif any(~isfinite(part(:)) | part(:)<1 | ...
                                part(:)>extent(k) | fix(part(:))~=part(:))
                            return
                        end
                        first=last+1;
                    end
                end
                rethrow(err)
            end
        end
        function b=sumAlong(x,s,dims,t,op,p)
            % Share bounded column packing between sum and point extrema.
            b=x;
            adding=nargin==4;
            if adding
                p=max(bits(x),get_default_prec());
            else
                maximum=double(strcmp(op,'max'));
            end
            for d=reshape(dims,1,[])
                if d>numel(s) || s(d)==1 || (~adding && s(d)==0), continue; end
                stride=prod(s(1:d-1));
                n=s(d);
                s(d)=1;
                groups=prod(s);
                whole=n>0 && groups>1 && n*groups<=8192;
                if whole
                    % No zero-filled intermediate when the kernel returns every group.
                    out=b;
                    out.emptyPrecision=p;
                else
                    out=multi.zeros(s,'Type',t,'Precision',p);
                end
                if n>0 && groups>0
                    rnd=get_default_round_mode();
                    % Pack independent columns without transposing the full array.
                    batch=min(groups,max(1,floor(8192/n)));
                    if batch==1
                        for k=0:groups-1
                            idx=multi.axisIndices(k,stride,n);
                            if adding
                                out.data(k+1)=multi_mex('sum',p,rnd,b.data(idx));
                            else
                                out.data(k+1)=multi_mex(op,p,rnd,b.data(idx));
                            end
                        end
                    else
                        for first=0:batch:groups-1
                            k=first:min(first+batch-1,groups-1);
                            if whole && stride==1
                                cols=reshape(b.data,n,[]);
                            else
                                idx=multi.axisIndices(k,stride,n);
                                cols=reshape(b.data(idx(:)),n,[]);
                            end
                            if adding
                                values=multi_mex('sum_axis',p,rnd,cols,1);
                            else
                                values=multi_mex('extreme_axis',p,rnd,cols,maximum);
                            end
                            if whole
                                out.data=reshape(values,s);
                            else
                                out.data(k+1)=values;
                            end
                        end
                    end
                end
                b=out;
            end
            multi.checkFiniteInterval(b,get_type(b));
        end
        function [s,dims,t]=reductionSpec(x,varargin)
            stored=isa(x,'multi');
            if stored, s=size(x.data); else, s=size(x); end
            dims=multi.reductionDims(s,varargin{:});
            if stored, t=storageType(x); else, t=get_type(x); end
        end
        function y=nativeResult(x,raw,t)
            % Preserve the metadata of from(raw,t) after a native operation.
            p=get_default_prec();
            multi.checkShape(size(raw));
            get_default_round_mode();
            y=x;
            y.data=raw;
            y.emptyPrecision=max(53,p);
            y=multi.preserveComplex(y,t);
        end
        function y=transformed(x,raw)
            multi.checkShape(size(raw));
            y=x;
            y.data=raw;
            y=multi.preserveComplex(y,storageType(x));
        end
        function z=matrixAligned(a,b,p,t)
            % Nonempty, nonscalar promoted matrices with checked dimensions.
            z=a;
            z.data=multi_mex('mtimes',p,get_default_round_mode(),a.data,b.data);
            multi.checkFiniteInterval(z,t);
        end
        function [sz,sa,sb,same]=binaryShape(x,y,isPower)
            % Validate the result before promotion, truth tests or expansion.
            mx=isa(x,'multi'); my=isa(y,'multi');
            if mx, sa=size(x.data); else, sa=size(x); end
            if my, sb=size(y.data); else, sb=size(y); end
            same=(mx || isa(x,'double')) && (my || isa(y,'double')) && ...
                numel(sa)==numel(sb) && all(sa==sb);
            if same
                multi.checkShape(sa);
                sz=sa;
                return
            end
            [ok,sz,sa,sb]=query_compatible_dims(sa,sb);
            if nargin==3 && isPower
                if ~ok, error('libis:multi:shape','Incompatible power dimensions.'); end
                same=isequal(sa,sb);
            elseif ~ok
                error('libis:multi:shape','Incompatible dimensions.');
            end
        end
        function dims=reductionDims(s,dims)
            % Normalize axes before touching the array or allocating output.
            if nargin==1
                if isequal(s,[0 0]), dims=[1 2]; return; end
                dims=find(s~=1,1);
                if isempty(dims), dims=1; end
            elseif isequal(dims,'all') || isequal(dims,"all")
                dims=1:numel(s);
            else
                validateattributes(dims,{'double'},{'vector','nonempty','integer','positive','finite'});
                if numel(unique(dims))~=numel(dims)
                    error('libis:multi:shape','Repeated dimension.');
                end
                dims=reshape(dims(dims<=numel(s)),1,[]);
            end
        end
        function [t,left,right]=pairTags(x,y)
            % Use the public promotion table once and reuse both stored tags.
            if isa(x,'multi') && isa(y,'multi')
                tx=storageType(x); ty=storageType(y);
                if tx==ty, t=tx; else, t=get_type(tx,ty); end
                left=tx==t; right=ty==t;
            else
                t=get_type(x,y);
                left=isa(x,'multi') && storageType(x)==t;
                right=isa(y,'multi') && storageType(y)==t;
            end
        end
        function [a,b]=convertPair(x,y,t,left,right)
            % The caller has already selected the common type.
            % A matching stored operand needs only the checks made before
            % from's identity return. Keep left-to-right validation.
            if left && right
                % Both operands already have the common tag. Validate left first.
                get_default_prec();
                sx=size(x.data); sy=size(y.data);
                multi.checkShape(sx);
                if numel(sx)~=numel(sy) || any(sx~=sy), multi.checkShape(sy); end
                a=x; b=y;
                return
            end
            if left
                get_default_prec();
                multi.checkShape(size(x.data));
                a=x;
            else
                a=multi.from(x,t);
            end
            if right
                get_default_prec();
                multi.checkShape(size(y.data));
                b=y;
            else
                b=multi.from(y,t);
            end
        end
        function tf=sameValues(matchNaN,x,varargin)
            % Compare to the first input without narrowing or scalar expansion.
            tf=false;
            if ~(isa(x,'multi') || (isa(x,'double') && ~issparse(x))), return; end
            for k=1:numel(varargin)
                b=varargin{k};
                if ~(isa(b,'multi') || (isa(b,'double') && ~issparse(b))), return; end
                if k==1
                    if isa(x,'multi')
                        sx=size(x.data); leftEmpty=isempty(x.data);
                    else
                        sx=size(x); leftEmpty=isempty(x);
                    end
                end
                if isa(b,'multi'), sb=size(b.data); else, sb=size(b); end
                if ~isequal(sx,sb), return; end
                if leftEmpty, continue; end
                % Same-shaped stored real doubles need no promotion.
                if ~matchNaN && isa(x,'multi') && isa(b,'multi') && ...
                        isa(x.data,'double') && isa(b.data,'double') && ...
                        isreal(x.data) && isreal(b.data)
                    get_default_prec();
                    multi.checkShape(sx);
                    if ~all(x.data==b.data,'all'), return; end
                    continue
                end
                [t,left,right]=multi.pairTags(x,b);
                if any(t=='RC') && (~all(isfinite(x),'all') || ~all(isfinite(b),'all'))
                    return
                end
                [a,b]=multi.convertPair(x,b,t,left,right);
                if ~matchNaN || any(t=='RC')
                    % Already promoted, nonempty operands with identical shapes.
                    multi.checkShape(sx);
                    p=get_default_prec();
                    if ~all(multi.binaryAligned('eq',a,b,t,p,sx,sx,sx,true),'all'), return; end
                elseif any(t=='dr')
                    % Real operands have no imaginary NaNs to compare.
                    if ~all((a==b) | (isnan(a) & isnan(b)),'all'), return; end
                else
                    for part={@real,@imag}
                        u=part{1}(a); v=part{1}(b);
                        if ~all((u==v) | (isnan(u) & isnan(v)),'all'), return; end
                    end
                end
            end
            tf=true;
        end
        function y=reduceTruth(op,x,varargin)
            % Lower and upper possible truth values are monotone under all/any.
            [possible,zero]=multi.truthMasks(x);
            y=feval(op,possible,varargin{:});
            if ~isempty(zero)
                certain=~zero;
                if ~isequal(y,feval(op,certain,varargin{:}))
                    error('libis:multi:domain','Interval truth value is indeterminate.');
                end
            end
        end
        function x=preserveComplex(x,t)
            % MATLAB may drop an all-zero imaginary component when indexing.
            if t=='z' && isreal(x.data), x.data=complex(x.data); end
        end
        function checkFiniteInterval(x,t)
            if any(t=='RC')
                if isempty(x.data), p=x.emptyPrecision; else, p=get_default_prec(); end
                if ~multi_mex('all_finite',p,get_default_round_mode(),x.data)
                    error('libis:multi:range','Nonfinite interval result.');
                end
            end
        end
        function z=binaryAligned(op,a,b,t,p,sz,sa,sb,same)
            % Promotion preserves the preflight shapes sz, sa and sb.
            compare=any(strcmp(op,{'eq','lt','le'}));
            if compare && ~strcmp(op,'eq') && any(t=='zcC')
                error('libis:multi:unsupported','Complex values have no ordering.');
            end
            if any(t=='dz')
                if ~compare, multi.requireNearest(); end
                raw=feval(op,a.data,b.data);
                if compare
                    z=raw;
                else
                    % Shape and common type were checked before dispatch.
                    % Reuse the value object instead of constructing empty r.
                    z=a;
                    z.data=raw;
                    z.emptyPrecision=p;
                    z=multi.preserveComplex(z,t);
                end
                return
            end
            if any(sz==0)
                if compare, z=false(sz); else, z=multi.zeros(sz,'Type',t,'Precision',p); end
                return
            end
            if any(t=='RC')
                if compare
                    % Native interval eq compares midpoints. MATLAB compares bounds.
                    mode=double(strcmp(op,'lt'))+2*double(strcmp(op,'le'));
                    if same
                        z=multi_mex('compare_bounds',p,get_default_round_mode(),a.data,b.data,mode);
                        return
                    elseif isscalar(a.data) || isscalar(b.data)
                        z=multi_mex('compare_scalar',p,get_default_round_mode(),a.data,b.data,mode);
                        return
                    end
                    % Ordering needs only one endpoint per operand.
                    if mode~=0
                        z=feval(op,imulti1(a),imulti0(b));
                        return
                    end
                    % Compare both endpoints in bounded column-major batches.
                    rnd=get_default_round_mode();
                    z=false(sz);
                    for first=1:8192:numel(z)
                        range=first:min(first+8191,numel(z));
                        [ia,ib]=multi.broadcastIndex(range-1,sz,sa,sb);
                        u=reshape(a.data(ia),[],1);
                        v=reshape(b.data(ib),[],1);
                        z(range)=multi_mex('compare_bounds',p,rnd,u,v,mode);
                    end
                    return
                elseif strcmp(op,'rdivide') && any(multi.containsZero(b),'all')
                    error('libis:multi:domain','Interval divisor contains zero.');
                end
            end
            % Bound the two expanded inputs and the MEX work arrays. Power
            % can change its result tag across a block, so keep it together.
            block=8192;
            count=prod(sz);
            rnd=get_default_round_mode();
            % Existing vector kernels accept one scalar without replication.
            scalarOp=(isscalar(a.data) || isscalar(b.data)) && ...
                any(strcmp(op,{'plus','minus','times','rdivide'}));
            if count>block && ~same && ~strcmp(op,'power')
                leftScalar=isscalar(a.data); rightScalar=isscalar(b.data);
                for first=1:block:count
                    range=first:min(first+block-1,count);
                    if scalarOp && leftScalar
                        ia=1; ib=range;
                    elseif scalarOp && rightScalar
                        ia=range; ib=1;
                    else
                        [ia,ib]=multi.broadcastIndex(range-1,sz,sa,sb);
                    end
                    u=reshape(a.data(ia),[],1);
                    v=reshape(b.data(ib),[],1);
                    part=multi_mex(op,p,rnd,u,v);
                    if first==1
                        if compare, raw=false(count,1); else, raw(count,1)=part(1); end
                    end
                    if compare, raw(range)=logical(part); else, raw(range)=part; end
                end
                raw=reshape(raw,sz);
            elseif same || scalarOp
                raw=multi_mex(op,p,rnd,a.data,b.data);
            else
                [u,v]=multi.expandData(a,b,sz,sa,sb);
                raw=multi_mex(op,p,rnd,u,v);
            end
            if compare
                z=logical(raw);
            else
                z=a;
                z.data=raw;
                multi.checkFiniteInterval(z,t);
            end
        end
        function [u,v]=expandData(a,b,sz,sa,sb)
            % The caller checks shape compatibility and handles empty results.
            u=a.data; v=b.data;
            if isequal(sa,sb), return; end
            ra=ones(size(sz)); rb=ra;
            ra(sa==1)=sz(sa==1); rb(sb==1)=sz(sb==1);
            if any(ra~=1), u=repmat(u,ra); end
            if any(rb~=1), v=repmat(v,rb); end
        end
        function [ia,ib]=broadcastIndex(offset,shape,sa,sb)
            % Decode each column-major coordinate once for both inputs.
            ia=ones(size(offset)); ib=ia;
            da=1; db=1;
            for axis=1:numel(shape)
                coord=mod(offset,shape(axis));
                if sa(axis)~=1
                    ia=ia+coord*da;
                    da=da*sa(axis);
                end
                if sb(axis)~=1
                    ib=ib+coord*db;
                    db=db*sb(axis);
                end
                offset=floor(offset/shape(axis));
            end
        end
        function idx=axisIndices(k,stride,n)
            % Map a zero-based output offset to a column-major input slice.
            first=1+mod(k,stride)+floor(k/stride)*(stride*n);
            if isscalar(k)
                idx=first:stride:first+(n-1)*stride;
            else
                idx=first+(0:n-1)'*stride;
            end
        end
        function y=unaryValue(op,x)
            t=get_type(x);
            if any(t=='dz')
                if any(strcmp(op,{'real','imag'})), t='d'; end
                raw=feval(op,x.data);
                % Native unary operations preserve dimensions. Match from's metadata.
                p=get_default_prec();
                get_default_round_mode();
                y=x;
                y.data=raw;
                y.emptyPrecision=max(p,53);
                y=multi.preserveComplex(y,t);
            else
                y=x;
                if ~isempty(x.data) && any(strcmp(op,{'real','imag'}))
                    y.data=multi_mex('auto_component',get_default_prec(),get_default_round_mode(),x.data,double(strcmp(op,'imag'))+2*any(t=='rR'));
                elseif ~isempty(x.data) && any(strcmp(op,{'uminus','conj'}))
                    y.data=multi_mex('auto_unary',get_default_prec(),get_default_round_mode(),x.data,double(strcmp(op,'conj')));
                else
                    y.data=multi_mex(op,bits(x),get_default_round_mode(),x.data);
                end
            end
        end
        function y=endpoint(op,x)
            y=x;
            if any(get_type(x)=='RC')
                % Cloning an endpoint preserves each component's own precision.
                p=x.emptyPrecision;
                if strcmp(op,'imulti_mid'), p=bits(x); end
                y.data=multi_mex(op,p,get_default_round_mode(),x.data);
            end
        end
        function y=predicate(op,x)
            if isa(x.data,'double')
                y=feval(op,x.data);
            else
                % Interval kernels combine both endpoints in one pass.
                % Preserve validation formerly performed by endpoint extraction.
                if isempty(x.data), p=x.emptyPrecision; else, p=get_default_prec(); end
                if any(get_type(x)=='RC'), get_default_round_mode(); end
                y=logical(multi_mex(op,p,0,x.data));
            end
        end
        function y=elementaryValue(op,x,grouped)
            % Native points may promote to complex. Intervals use enclosures.
            t=get_type(x);
            if any(t=='dz')
                multi.requireNearest();
                v=feval(op,x.data);
                if ~isreal(v), t='z'; end
                if isa(x,'multi') && isa(v,'double') && ~issparse(v)
                    y=multi.nativeResult(x,v,t);
                else
                    y=multi.from(v,t);
                end
            elseif any(t=='RC')
                y=intervalImage(x,op);
            else
                p=max(bits(x),get_default_prec());
                y=x;
                if grouped
                    y.data=multi_mex('elementary',p,get_default_round_mode(),x.data,op);
                else
                    y.data=multi_mex(op,p,get_default_round_mode(),x.data);
                end
            end
        end
        function y=signedRange(v,b,axisSign)
            % v is nonnegative. Include both limits when the sign is uncertain.
            l=imulti0(b); h=imulti1(b);
            neg=l<0; pos=h>0; axis=l<=0 & h>=0;
            if isa(axisSign,'multi')
                neg=neg | (axis & imulti0(axisSign)<=0);
                pos=pos | (axis & imulti1(axisSign)>=0);
            else
                pos=pos | axis;
            end
            lo=imulti0(v); hi=imulti1(v);
            minusHi=-hi; minusLo=-lo;
            lo.data(neg)=minusHi.data(neg);
            hi.data(~pos)=minusLo.data(~pos);
            y=imulti(lo,hi);
        end
        function a=create(name,varargin)
            t='r';
            opts={};
            specified={};
            while numel(varargin)>=2 && (ischar(varargin{end-1}) || isstring(varargin{end-1}))
                key=char(varargin{end-1});
                value=varargin{end};
                varargin(end-1:end)=[];
                if any(strcmp(key,specified)) || (~isempty(specified) && ...
                        (strcmp(key,'like') || any(strcmp('like',specified))))
                    error('libis:multi:option','Duplicate or conflicting options.');
                end
                specified{end+1}=key;
                switch key
                    case 'Type'
                        t=value;
                    case 'Precision'
                        opts={'Precision',value};
                    case 'like'
                        t=get_type(value);
                        if ~any(t=='dz'), opts={'Precision',bits(value)}; end
                    otherwise
                        error('libis:multi:option','Unknown creation option.');
                end
            end
            if isempty(varargin), varargin={1}; end
            dims=[varargin{:}];
            validateattributes(dims,{'double'},{'row','nonempty','finite','integer','nonnegative','<=',double(intmax('int32'))});
            if numel(varargin)>1 && numel(dims)~=numel(varargin)
                error('libis:multi:shape','Expected a size vector or scalar dimensions.');
            end
            if isscalar(dims), dims=[dims dims]; end
            multi.checkShape(dims);
            if strcmp(name,'eye') && numel(dims)>2
                error('libis:multi:shape','Invalid dimensions.');
            end
            prototype=multi.from(0,t,opts{:});
            t=get_type(prototype);
            if any(t=='RC') && any(strcmp(name,{'nan','inf'}))
                error('libis:multi:domain','Interval bounds must be finite.');
            end
            if strcmp(name,'rand') || any(t=='dz')
                values=feval(name,dims);
                if any(t=='dz')
                    % The validated prototype already has the requested metadata.
                    a=prototype;
                    a.data=values;
                    a=multi.preserveComplex(a,t);
                else
                    a=multi.from(values,t,opts{:});
                end
            else
                % Only this freshly converted scalar has known uniform precision.
                p=prototype.emptyPrecision;
                a=prototype;
                a.data=multi_mex(['set_' name],p,0,t,dims);
            end
        end
    end
    methods (Static)
        function a=zeros(varargin)
            % ZEROS  Create an array of zeros.
            %   multi.zeros(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('zeros',varargin{:});
        end
        function a=ones(varargin)
            % ONES  Create an array of ones.
            %   multi.ones(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('ones',varargin{:});
        end
        function a=nan(varargin)
            % NAN  Create NaN point values. R and C are rejected.
            %   multi.nan(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('nan',varargin{:});
        end
        function a=inf(varargin)
            % INF  Create positive infinities. R and C are rejected.
            %   multi.inf(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('inf',varargin{:});
        end
        function a=rand(varargin)
            % RAND  Convert real MATLAB double random samples to the target type.
            %   multi.rand(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('rand',varargin{:});
        end
        function a=eye(varargin)
            % EYE  Create a two-dimensional identity matrix, possibly rectangular.
            %   multi.eye(sz,'Type',t) defaults to r when options are omitted.
            %   Use 'Precision',bits for r,c,R,C or 'like',x in either syntax.
            a=multi.create('eye',varargin{:});
        end
    end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

function test_multi_dispatch()
% Direct gateway checks deliberately bypass MATLAB method argument checks.
for k=1:24
    idx=ith_to_index(k,[2;3;4]);
    assert(index_to_ith(idx,[2 3 4])==k);
end
node=multi(1);
for n=double(intmax('int32'))+[-1 0]
    rejected=false;
    try
        unused=multi_mex('matgen_dhToda',64,0,n,1,node.data,node.data); %#ok<NASGU>
    catch err
        rejected=contains(err.message,'Invalid dhToda dimensions.');
    end
    assert(rejected);
    assert(double(matgen_dhToda(1,1,node,node))==1);
end
a=multi(8);
assert(double(log2(a))==3);
for name={'ge','gt','ne'}
    assert(multi_mex(name{1},64,0,a.data,multi(2).data)==1);
end
for tag='dzrcR'
    x=multi.from([1 2],tag);
    for fn={@min,@max}
        rejected=false;
        try
            unused=fn{1}(x,[],[2 2]); %#ok<NASGU>
        catch err
            rejected=startsWith(err.identifier,'MATLAB:') || strcmp(err.identifier,'libis:multi:shape');
        end
        assert(rejected);
        assert(isscalar(fn{1}(x,[],[1 2])));
    end
end
emptyBox=multi.zeros(0,3,'Type','R');
for op={'missing','pow','root'}
    rejected=false;
    try
        unused=multi_mex('enclose',64,0,emptyBox.data,op{1},0); %#ok<NASGU>
    catch err
        rejected=strcmp(err.identifier,'libis:multi:domain');
    end
    assert(rejected);
end
for op={'log','acos','root','pow'}
    raw=multi_mex('enclose',64,0,emptyBox.data,op{1},2);
    assert(isequal(size(raw),[0 3]));
end
interval=imulti(2,8);
% Every point-only handler must reject interval storage before conversion.
for tag='RC'
    box=multi.from(2,tag);
    for op={'angle','abs','sqrt','exp','log','log2','log10','elementary', ...
            'power','mrdivide','mldivide','inv','eig','eig_verify','matgen_dhToda'}
        args={box.data};
        switch op{1}
            case 'elementary', args={box.data,'sin'};
            case {'power','mrdivide','mldivide'}, args={a.data,box.data};
            case 'matgen_dhToda', args={1,1,a.data,box.data};
        end
        rejected=false;
        try
            unused=multi_mex(op{1},64,0,args{:}); %#ok<NASGU>
        catch e
            rejected=strcmp(e.identifier,'MATLAB:multi_mex') && contains(e.message,'Point-only');
        end
        assert(rejected,'Expected point-only rejection for %s (%s)',op{1},tag);
    end
end
upper=multi_mex('imulti_mag',64,0,interval.data);
lower=multi_mex('imulti_mig',64,0,interval.data);
assert(double(multi(upper))==8 && double(multi(lower))==2);
q=multi_mex('mrdivide',64,0,a.data,multi(2).data);
assert(double(multi(q))==4);
assert(double(log(multi(1)))==0 && double(exp(multi(0)))==1);
assert(abs(double(log10(multi(100)))-2)<1e-13);
assert(isequal(double(log2(multi([1 2;4 8]))),[0 1;2 3]));
assert(isequal(double(multi.eye(2)),eye(2)));
assert(isequal(double(multi.ones(2,3)),ones(2,3)));
assert(isequal(double(multi.zeros(1,2)),zeros(1,2)));
assert(isequal(double(a./multi(2)),4));
assert(isequal(double(a.^multi(2)),64));
% Compare dynamic command and dimension forwarding with MATLAB.
for dims = {{3}, {2,3}, {[2 3]}}
    args=dims{1};
    for op = {'zeros','ones','eye','nan','inf'}
        name=op{1};
        expected=feval(name,args{:});
        actual=multi(['set_' name],'r',args{:});
        assert(isequaln(double(actual),expected),name);
    end
end
b=multi([2 1;1 2]);
% multi5 forwards the actual requested count, subject to the command limit.
for count=1:4
    result=cell(1,count);
    [result{:}]=multi5('eig_verify',b.data);
    assert(all(cellfun(@isstruct,result)));
    assert(norm(sort(double(multi(result{min(count,2)})))-[1;3])<1e-12);
end
multi5('eig_verify',b.data);
for tag='dzrcRC'
    a3=multi.ones([2 1 3],'Type',tag);
    assert(isequal(size(a3),[2 1 3]) && get_type(a3)==tag);
    assert(isequal(size(sum(a3,3)),[2 1]));
    pages=evalc('disp_display(a3,''A'')');
    assert(contains(pages,'A(:,:,3) ='));
end
before=multi_mex('get_multi',128,0,1/3);
bad={@() multi_mex('get_s',64,0,a.data,char(0),3), ...
     @() multi_mex('get_s',64,0,a.data,char(256+101),3), ...
     @() multi_mex('get_s',64,0,a.data,'',3), ...
     @() multi_mex('get',64,0,a.data,char(256+114)), ...
     @() multi_mex('complex',64,1,1,single(2)), ...
     @() multi_mex('complex',64,1,1,[1 2]), ...
     @() multi_mex('get_imulti',64,1,1,single(2)), ...
     @() multi_mex('get_imulti',64,1,2,1), ...
     @() multi_mex('plus',64,1,a.data,single(1)), ...
     @() multi_mex('log2',64,1,a.data,a.data), ...
     @() multi_mex('plus',64,1,a.data), ...
     @() multi_mex('missing',64,1,a.data), ...
     @() multi_mex('get',64,1,a.data,'rr'), ...
     @() multi_mex('eig',64,1,b.data,1), ...
     @() multi_mex('eig_verify',64,1,b.data,2+1i), ...
     @() multi_mex('get_multi',64,1,1,2), ...
     @() multi_mex('set_eye',64,1,'r',2,2,2), ...
     @() multi_mex('set_zeros',64,1,'a',2), ...
     @() too_many(b.data)};
for k=1:numel(bad)
    failed=false;
    try
        unused=bad{k}(); %#ok<NASGU>
    catch e
        failed=startsWith(e.identifier,'MATLAB:multi_mex');
    end
    assert(failed,'Unexpected gateway result for rejection case %d',k);
    assert(isequal(before,multi_mex('get_multi',128,0,1/3)));
    assert(double(log2(a))==3);
end
% Reject inside the handler after changing precision and rounding.
rect=multi(ones(2,3));
for k=1:16
    failed=false;
    try
        unused=multi_mex('eig',53,(-1)^k,rect.data); %#ok<NASGU>
    catch e
        failed=startsWith(e.identifier,'MATLAB:multi_mex');
    end
    assert(failed && isequal(before,multi_mex('get_multi',128,0,1/3)));
    assert(isequal(double(rect+rect),2*ones(2,3)));
end
standard_methods();
sort_cases();
nd_arrays();
shape_preflight();
assignment_growth();
precision_reuse();
precision_records();
batched_operations();
empty_means();
split_factors();
axis_bounds();
additional_paths();
reduction_rounding();
property_and_bound_checks();
checked_conversion_and_bounds();
disp('DISPATCH PASS')
end

function checked_conversion_and_bounds()
% Existing single-output calls and checked two-output calls must agree.
for t='rc'
    x=multi.from([0 -1 1 Inf -Inf NaN],t);
    target='d'; if t=='c', target='z'; end
    [value,ok]=multi_mex('get',113,0,x.data,target);
    assert(islogical(ok) && isscalar(ok) && ok);
    assert(isequaln(value,multi_mex('get',113,0,x.data,target)));
    a=multi.from([1 2],t); b=multi.from([2 3],t);
    [raw,ok]=multi_mex('get_imulti',113,0,a.data,b.data);
    assert(ok && isequaln(raw,multi_mex('get_imulti',113,0,a.data,b.data)));
    [raw,ok]=multi_mex('get_imulti',113,0,b.data,a.data);
    assert(~ok && isempty(raw));
    standard_reject(@()imulti(b,a),'libis:multi:domain');
end
for text={'1e1000','-1e-1000'}
    a=multi.from(text{1},'r');
    [~,ok]=multi_mex('get',113,0,a.data,'z');
    assert(~ok);
    z=complex(multi(1),a);
    [~,ok]=multi_mex('get',113,0,z.data,'z');
    assert(~ok);
end
a=multi.from(1+2i,'c'); b=multi.from(2+1i,'c');
standard_reject(@()imulti(a,b),'libis:multi:domain');
disp('CHECKED CAST PASS')
end

function property_and_bound_checks()
% Exercise public dot references, promotion, narrowing and every record position.
for t='dzrcRC'
    a=multi.from([1 2 3],t);
    raw=a.data;
    assert(isequaln(raw,builtin('subsref',a,substruct('.','data'))));
    assert(isequal(a.emptyPrecision,builtin('subsref',a,substruct('.','emptyPrecision'))));
    assert(isequaln(a(2).data,raw(2)));
    assert(isequal(get_type(a+1),get_type(t,'d')) && isequal(1+a,a+1));
    assert(isequal(get_type(a+1i),get_type(t,'z')) && isequal(1i+a,a+1i));
    if any(t=='rcRC')
        names=fieldnames(raw);
        for k=1:3
            bad=raw;
            bad(k).(names{end})=[];
            standard_reject(@()gateway_value('max_prec',64,0,bad),'MATLAB:multi_mex');
        end
    end
end
for t='rc'
    a=multi.from([0 realmin*eps 1],t);
    if t=='r', b=multi.from(a,'d'); else, b=multi.from(a,'z'); end
    assert(isequal(double(b),[0 realmin*eps 1]));
end
standard_reject(@()imulti(1+2i,2+1i),'libis:multi:domain');
standard_reject(@()imulti([-Inf 1],[0 2]),'libis:multi:domain');
assert(isequal(size(imulti(zeros(0,2),zeros(0,2))),[0 2]));
disp('PROPERTY AND BOUNDS PASS')
end

function batched_operations()
old=get_default_round_mode();
guard=onCleanup(@()set_default_round_mode(old)); %#ok<NASGU>
for t='dzrcRC'
    set_default_round_mode(0);
    x=multi.from(reshape(mod(1:24,7),[1 4 2 3]),t);
    [y,idx]=sort(x,2,'descend');
    [ref,order]=sort(double(x),2,'descend');
    assert(isequal(double(y),ref) && isequal(idx,order) && get_type(y)==t);
    for n=[8191 8192 8193]
        a=multi.from(ones(1,n),t); b=multi.from(2,t);
        assert(isequal(double(a-b),-ones(1,n)) && isequal(double(b-a),ones(1,n)));
    end
    if any(t=='dz'),continue;end
    for mode=-1:1
        set_default_round_mode(mode);
        q=multi.from(reshape([1e30 1 -1e30 1/3 -2 7],[2 3]),t,'Precision',53);
        r=multi.from(reshape([2 -3 5 -7 11 1/7],[2 3]),t,'Precision',256);
        a=cat(3,q,r);
        for dim=1:3
            z=sum(a,dim);
            order=[dim setdiff(1:3,dim,'stable')];
            cols=reshape(permute(a.data,order),size(a,dim),[]);
            ref=z.data;
            for j=1:size(cols,2)
                ref(j)=multi_mex('sum',max(get_default_prec(),bits(a)),mode,cols(:,j));
            end
            assert(isequal(ref,z.data) && get_type(z)==t);
        end
        assert(isequal(sum(a,[3 1]),sum(sum(a,3),1)));
    end
    set_default_round_mode(0);
    v=multi.from(ones(2,4097),t);
    assert(isequal(double(sum(v,1)),2*ones(1,4097)));
    for bad={0,2,NaN,[],1i}
        standard_reject(@()axis_result(v.data,bad{1}),'MATLAB:multi_mex');
    end
    standard_reject(@()axis_result([],1),'MATLAB:multi_mex');
    z=sum(v,1); assert(isequal(axis_result(v.data,1),z.data));
end
for t='rc'
    raw=[0 -0 NaN Inf 2 1;-0 0 3 -Inf 2 1];
    if t=='c', raw(:,5:6)=[1i -1;-1i 1]; end
    a=multi.from(raw,t,'Precision',113);
    for flag=0:1
        ops={'min','max'}; op=ops{flag+1};
        y=feval(op,a,[],1);
        for col=1:size(raw,2)
            expected=multi_mex(op,max(113,get_default_prec()),0,a.data(:,col));
            assert(isequal(expected,y.data(col)));
        end
        x=multi.from(reshape(mod(1:16392,17),[3 2 2 1366]),t);
        got=feval(op,x,[],2);
        assert(isequal(double(got),feval(op,double(x),[],2)));
    end
end
for bad={-1,2,NaN,[],1i}
    standard_reject(@()multi_mex('extreme_axis',64,0,a.data,bad{1}),'MATLAB:multi_mex');
end
standard_reject(@()multi_mex('extreme_axis',64,0,v.data,0),'MATLAB:multi_mex');
lo=imulti([0 0 2],[2 1 3]); hi=imulti([1 1 4],[1 2 4]);
assert(isequal(lo==hi,[false false false]) && all(lo==lo));
assert(isequal(lo<hi,[false false true]) && isequal(lo<=hi,[false true true]));
a=imulti(1+1i,3+3i); b=imulti(2+1i,2+3i);
assert(a==a && ~(a==b));
standard_reject(@()gateway_value('compare_bounds',64,0,a.data,b.data,1),'MATLAB:multi_mex');
standard_reject(@()gateway_value('compare_bounds',64,0,lo.data,b.data,0),'MATLAB:multi_mex');
for t='rcRC'
    x=multi.from(reshape(1:24,[2 3 2 2]),t,'Precision',113);
    for d=[1 2 4]
        y=prod(x,d); assert(isequal(double(y),prod(double(x),d)) && get_type(y)==t);
    end
    assert(isequal(prod(x,[2 1]),prod(prod(x,2),1)));
    v=multi.from(ones(2,4097),t);
    assert(isequal(double(prod(v,1)),ones(1,4097)));
    standard_reject(@()gateway_value('prod_axis',64,0,v.data,2),'MATLAB:multi_mex');
end
point=imulti(1);
assert(isequal(lo<point,[false false false]) && isequal(point<lo,[false false true]));
assert(isequal(lo<=point,[false true false]));
standard_reject(@()gateway_value('compare_scalar',64,0,lo.data,hi.data,0),'MATLAB:multi_mex');
standard_reject(@()gateway_value('compare_bounds',64,0,lo.data,point.data,0),'MATLAB:multi_mex');
for t='cC'
    x=multi.from([1+2i 3+4i],t);
    assert(isequal(double(real(x)),[1 3]) && isequal(double(imag(x)),[2 4]));
    assert(isequal(x==x(1),[true false]) && isequal(x(2)==x,[false true]));
end
for t='rcRC'
    u=ones(2,8193); u(:,[1 8192 8193])=[2 3 5;3 4 2];
    x=multi.from(u,t);
    assert(isequal(double(prod(x,2)),[30;24]));
    standard_reject(@()gateway_value('prod_axis',64,0,x.data,1,point.data),'MATLAB:multi_mex');
end
for t='rcRC'
    a=multi.from(2,t,'Precision',113);
    v=multi.from(reshape(1:24,[2 1 3 4]),t,'Precision',256);
    w=repmat(a,size(v));
    assert(bits(v)==256 && isequal(get_prec(v),repmat(int32(256),size(v))));
    for op={'plus','minus','times','rdivide'}
        q=feval(op{1},v,a); r=feval(op{1},v,w);
        assert(isequaln(q.data,r.data));
        q=feval(op{1},a,v); r=feval(op{1},w,v);
        assert(isequaln(q.data,r.data));
    end
    data=[a.data v.data(1)];names=fieldnames(data);
    assert(bits(multi(data))==256);
    data(2).(names{end})=[];
    standard_reject(@()gateway_value('max_prec',64,0,data),'MATLAB:multi_mex');
end
u=imulti([-1 0 1],[1 0 2]);
assert(isequal(multi.containsZero(u),[true true false]));
v=imulti([-1-1i -1+1i 1-1i],[1+1i 1+2i 2+1i]);
assert(isequal(multi.containsZero(v),[true false false]));
% Point zero, origin containment and possible truth are distinct.
[zero,possible]=multi_mex('contains_zero',64,0,u.data);
assert(isequal(zero,[true true false]) && isequal(possible,[true false true]));
w=imulti([0 -1i 1i],[0 1i 2i]);
[zero,possible]=multi_mex('contains_zero',64,0,w.data);
assert(isequal(zero,[true true false]) && isequal(possible,[false true true]));
assert(any(w) && ~all(w));
standard_reject(@()logical(w),'libis:multi:domain');
for tag='dzrcRC'
    q=multi.from([0 1],tag);
    assert(isequal(logical(q),[false true]) && isequal(~q,[true false]));
    assert(isequal(q.^q,multi.from([1 1],tag)));
end
standard_reject(@()gateway_value('contains_zero',64,0,1),'MATLAB:multi_mex');
a=multi.from(reshape(1:6,[2 1 3]),'R');b=multi.from(1:4,'R');
assert(isequal(a<b,double(a)<double(b)) && isequal(b<=a,double(b)<=double(a)));
assert(isa(multi('empty','d').data,'double') && isempty(multi('empty','d')));
for t='rc'
    x=multi.from(reshape((1:12)/3,[2 3 2]),t,'Precision',53);
    y=multi.from(reshape((1:12)/7,[2 3 2]),t,'Precision',113);
    p=max(get_default_prec(),113);
    for op={'plus','times'}
        z=feval(op{1},x,y);
        ref=multi_mex(op{1},p,get_default_round_mode(),x.data,y.data);
        assert(isequaln(z.data,ref) && z.emptyPrecision==x.emptyPrecision);
    end
    standard_reject(@()gateway_value('auto_pair',64,0,x.data,y.data(1),1),'MATLAB:multi_mex');
    standard_reject(@()gateway_value('auto_pair',64,0,x.data,y.data,8),'MATLAB:multi_mex');
end
for t='cC'
    x=multi.from(1+2i,t,'Precision',53);
    y=multi.from(1+2i,t,'Precision',256);
    v=x.data;names=fieldnames(v);
    for j=numel(names)-3:numel(names),v.(names{j})=y.data.(names{j});end
    a=multi(v);
    assert(bits(real(a))==256 && bits(imag(a))==256 && bits(real(x))==53);
    standard_reject(@()gateway_value('auto_component',64,0,v,NaN),'MATLAB:multi_mex');
    v.(names{end})=[];
    standard_reject(@()multi(v),'MATLAB:multi_mex');
    standard_reject(@()gateway_value('auto_component',64,0,v,0),'MATLAB:multi_mex');
end
for t='rc'
    a=multi.from(reshape(1:12,[2 3 2]),t,'Precision',53);
    b=multi.from(reshape(2:13,[2 3 2]),t,'Precision',256);
    assert(~any(a==b,'all'));
    if t=='r',assert(all(a<b,'all') && all(a<=b,'all'));end
    for op={'minus','rdivide'}
        z=feval(op{1},a,b);
        ref=multi_mex(op{1},max(256,get_default_prec()),get_default_round_mode(),a.data,b.data);
        assert(isequaln(z.data,ref) && z.emptyPrecision==a.emptyPrecision);
    end
    standard_reject(@()gateway_value('auto_pair',64,0,a.data,b.data,4),'MATLAB:multi_mex');
    standard_reject(@()gateway_value('auto_pair',64,0,a.data,b.data,2.5),'MATLAB:multi_mex');
end
for t='rR'
    a=multi.from([1 2],t,'Precision',53);
    assert(bits(real(a))==53 && bits(imag(a))==53 && all(double(imag(a))==0));
    standard_reject(@()gateway_value('auto_component',64,0,a.data,0),'MATLAB:multi_mex');
end
for t='RC'
    a=multi.from([1 2],t);raw=a.data;
    assert(multi_mex('all_finite',64,0,raw) && multi_mex('all_finite',64,0,raw([])));
    v=multi.from(Inf,'r');names=fieldnames(raw);fields=struct2cell(v.data);
    for k=1:4,raw(1).(names{k})=fields{k};end
    assert(~multi_mex('all_finite',64,0,raw));
    raw(2).(names{end})=[];
    standard_reject(@()gateway_value('all_finite',64,0,raw),'MATLAB:multi_mex');
end
disp('L OPERATIONS PASS');
for t='dzrcRC'
    a=multi.from([1 2],t);
    b=a;b(3)=a(1);b(5)=a(2);
    assert(isequal(double(b),[1 2 1 0 2]) && isequal(double(a),[1 2]));
    assert(isequal(double(-a),[-1 -2]) && isequal(double(conj(a)),[1 2]));
    if any(t=='rcRC')
        x=multi.from([1 2],t,'Precision',53);
        assert(bits(-x)==53 && bits(conj(x))==53);
        for mode=[NaN Inf -1 0.5 2]
            standard_reject(@()gateway_value('auto_unary',64,0,x.data,mode),'MATLAB:multi_mex');
        end
    end
end
disp('M UNARY PASS');
for t='dzrcRC'
    a=multi.ones([2 1 2],'Type',t);
    b=cat(4,a,a);
    assert(isequal(size(b),[2 1 2 2]) && get_type(b)==t && double(b(8))==1);
    [u,v,tag]=multi.align(a,a);
    assert(tag==t && isequal(u,v));
    if any(t=='rcRC')
        for prec=[2 53 113 256]
            z=multi.zeros([0 2 3],'Type',t,'Precision',prec);
            assert(bits(z)==prec && bits(multi.ones(1,'like',z))==prec);
        end
    end
end
disp('N FACTORY PASS');
for t='dzrcRC'
    a=multi.from(ones(2,2,3,1),t);
    b=multi.from(ones(2,2,1,4),t);
    z=pagemtimes(a,b);
    assert(isequal(size(z),[2 2 3 4]) && get_type(z)==t && all(double(z)==2,'all'));
    x=multi.from(ones(4,5,3),t);
    assert(all(double(sum(x,1))==4,'all') && all(double(mean(x,2))==1,'all'));
    assert(all(double(prod(x,3))==1,'all') && get_type(reshape(x,[],1))==t);
end
disp('O REDUCTION PASS');
for t='dz'
    a=multi.from([1 2;3 4],t);
    b=multi.from(eye(2),t);
    y=a*b;
    assert(get_type(y)==t && y.emptyPrecision==max(53,get_default_prec()));
    assert(isequal(double(y),[1 2;3 4]) && all(a==y,'all'));
    z=multi.from(zeros(2,0),t)*multi.from(zeros(0,3),t);
    assert(get_type(z)==t && isequal(double(z),zeros(2,3)));
end
for t='rcRC'
    for q=[2 113 256]
        a=multi.from('0.5',t,'Precision',q);
        b=multi.from(0.5,t,'Precision',q);
        assert(get_type(a)==t && bits(a)==q && bits(b)==q && isequaln(a.data,b.data));
    end
end
x=multi.from([1 2;3 4],'R');
assert(isequal(double(max(x)),[3 4]) && isequal(double(min(x,[],2)),[1;3]));
disp('P OPERANDS PASS');
for t='dr'
    lo=multi.from([0 1],t);
    hi=multi.from([1 2],t);
    y=imulti(lo,hi);
    assert(isequal(double(imulti0(y)),[0 1]) && isequal(double(imulti1(y)),[1 2]));
    failed=false;
    try
        imulti(hi,lo);
    catch err
        failed=strcmp(err.identifier,'libis:multi:domain');
    end
    assert(failed);
end
y=multi.from(-1,'d').^0.5;
assert(get_type(y)=='z' && abs(double(y)-1i)<1e-14);
for t='dzrcRC'
    a=multi.from([3 1 3;2 1 2],t);
    assert(double(a(2,3))==2 && get_type(a(2,3))==t);
    y=sort(a,2);
    [b,idx]=sort(a,2);
    assert(isequaln(y.data,b.data) && isequal(idx,[2 1 3;2 1 3]));
    if any(t=='dz')
        assert(get_type(min(a))==t && get_type(max(a,a))==t);
    end
end
disp('Q SELECTION PASS');
for t='dz'
    a=multi.from(eye(2),t);
    failed=false;
    try
        multi.reduce(@sparse,a);
    catch err
        failed=strcmp(err.identifier,'libis:multi:type');
    end
    assert(failed && isequal(double(multi.reduce('max',eye(2))),[1 1]));
    assert(get_type(sin(a))==t && get_type(diag(a))==t);
end
for t='dzrcRC'
    v=multi.from([1 2 3],t);
    for k=[-2 0 1]
        a=diag(v,k);
        assert(isequal(double(a),diag([1 2 3],k)));
        assert(isequal(double(diag(a,k)),[1;2;3]));
        assert(isequal(size(diag(a,9)),[0 1]));
    end
end
for t='RC'
    x=multi.from((1:91)',t);
    y=multi.from(1:91,t);
    assert(isequal(x==y,logical(eye(91))));
    assert(isequal(reshape(x,1,1,91)==y,reshape(1:91,1,1,91)==(1:91)));
end
a=imulti([0;1],[2;3]);b=imulti([1 2],[1 4]);
assert(~any(a==b,'all') && isequal(a<=b,logical([0 1;0 0])));
u=multi.from([1;2],'R');v=multi.from([1 2],'R');
assert(isequal(double(u.^v),[1 1;2 4]));
disp('R RANGE PASS');
for tag='dzrcRC'
    a=multi.from([1;2],tag);
    joined=cat(2,a,a);
    assert(get_type(joined)==tag && isequal(double(joined),[1 1;2 2]));
end
raw=[1+2i 3;4i 5-2i];
a=multi.from(raw,'z');
assert(isequal(double(a'),raw') && get_type(a')=='z');
pages=reshape(1:24,2,3,2,2).*1i;
b=multi.from(pages,'z');
assert(isequal(double(pagectranspose(b)),conj(permute(pages,[2 1 3 4]))));
for result={abs(a),angle(a),norm(a,'fro')}
    assert(get_type(result{1})=='d' && result{1}.emptyPrecision==max(53,get_default_prec()));
end
assert(isequal(double(abs(a)),abs(raw)) && isequal(double(angle(a)),angle(raw)));
assert(double(norm(a,'fro'))==norm(raw,'fro'));
assert(get_type(trace(a))=='z' && double(trace(a))==6);
assert(double(trace(multi.from(diag([1e16 1 -1e16]),'d')))==sum([1e16;1;-1e16]));
disp('S FUSION PASS');
for tag='dzrcRC'
    a=multi.from(eye(2),tag);
    b=multi.from(ones(2,2,3),tag);
    c=pagemtimes(a,b);
    assert(get_type(c)==tag && isequal(double(c),ones(2,2,3)));
    assert(get_type(a*a)==tag && isequal(double(a*a),eye(2)));
    assert(isequal(double(2+a),2+eye(2)) && isequal(a,eye(2)));
    assert(get_type(cat(2,a,a,a))==tag && isreal(a)==any(tag=='drR'));
    assert(all(isfinite(a),'all') && ~any(isinf(a) | isnan(a),'all'));
    assert(get_type(reshape(a,1,4))==tag && isequal(double(-a),-eye(2)));
    assert(isequal(double(imag(a)),zeros(2)));
end
disp('T TAG PASS');
for tag='dzrcRC'
    a=multi.from(eye(2),tag);
    assert(isequal(a,eye(2),a) && isequaln(eye(2),a,a));
    assert(~isequal(a,a,ones(2)) && ~isequaln(a,ones(4,1)));
    e=multi.from(zeros(0,2),tag);
    assert(isequal(e,zeros(0,2),e) && ~isequal(e,[]));
end
a=multi.from(complex(NaN,1),'z');
assert(isequaln(a,a) && ~isequal(a,a) && ~isequaln(a,complex(NaN,2)));
a=imulti(0,2);b=imulti(-1,3);
assert(~isequal(a,b) && ~isequaln(complex(a,a),complex(a,b)));
a=multi.from([2 -1 3],'R');
v=a.^[2 0.5 2];
assert(get_type(v)=='C' && isequal(v(1),4) && isequal(v(3),9));
assert(isequal(multi.from(0,'R').^0,1));
disp('U REUSE PASS');
disp('K PRECISION PASS');
disp('J SCALAR PASS');
disp('H BOUNDS PASS');
disp('SHAPE AND BOUNDS PASS');
disp('BATCHED OPERATIONS PASS');
end

function v=gateway_value(varargin)
% Request one output so the handler validates the operands.
v=multi_mex(varargin{:});
end

function v=axis_result(x,d)
v=multi_mex('sum_axis',max(64,get_default_prec()),0,x,d);
end

function precision_records()
global default_round_mode default_prec
prec=get_default_prec(); restorePrec=onCleanup(@()set_default_prec(prec)); %#ok<NASGU>
old=get_default_round_mode();
guard=onCleanup(@()set_default_round_mode(old)); %#ok<NASGU>
for t='dr'
    point=multi.from(1,t);
    default_round_mode=2;
    failed=false;
    try
        imulti(point,point);
    catch err
        failed=strcmp(err.identifier,'libis:multi:round');
    end
    default_round_mode=old;
    assert(failed);
end
for t='dzrcRC'
    e=multi.zeros([2 0 1 3],'Type',t);
    for op={@isfinite,@isinf,@isnan}
        y=op{1}(e);
        assert(islogical(y) && isequal(size(y),size(e)));
    end
    default_prec=NaN;
    assert(isempty(isfinite(e)));
    default_prec=prec;
    if any(t=='dz')
        a=multi.from([1 2],t); b=multi.from([3;4],t);
        for p=[24 113]
            set_default_prec(p);
            for op={@plus,@minus,@times,@rdivide}
                v=op{1}(a,b); ref=op{1}(a.data,b.data);
                assert(isequal(v.data,ref) && get_type(v)==t && v.emptyPrecision==max(p,53));
                assert(isequal(a.data,[1 2]) && isequal(b.data,[3;4]));
            end
        end
        set_default_prec(prec);
        continue
    end
    assert(isa(get_prec(e),'int32') && isequal(size(get_prec(e)),size(e)));
    a=multi.from(zeros(2,1,1,2),t,'Precision',53);
    x=a.data; names=fieldnames(x); n=numel(names);
    p=[53 113 256 1024];
    for j=1:4
        q=multi.from(1,'r','Precision',p(j)); v=struct2cell(q.data);
        k=4*mod(j-1,n/4);
        for h=1:4, x(j).(names{k+h})=v{h}; end
    end
    original=multi(x);
    x=orderfields(x,[1 n:-1:2]);
    % Each operand has a distinct field order. Check full output records.
    reordered=multi(x);
    z=original+reordered; ref=original+original;
    assert(isequal(z.data,ref.data));
    expect=reshape(int32(p),size(x));
    assert(isequal(get_prec(multi(x)),expect));
    bad=x; bad(4).(names{n})=[];
    standard_reject(@()multi(bad),'MATLAB:multi_mex');
    standard_reject(@()get_record_precision(bad),'MATLAB:multi_mex');
    assert(isequal(get_record_precision(x),expect));
    for k=0:4:n-1
        s=a.data;
        for j=1:2
            val=[NaN Inf]; q=multi.from(val(j),'r'); v=struct2cell(q.data);
            for h=1:4, s(j).(names{k+h})=v{h}; end
        end
        b=multi(s);
        for mode=-1:1
            set_default_round_mode(mode);
            assert(isequal(isfinite(b),reshape(logical([0 0 1 1]),size(s))));
            assert(isequal(isnan(b),reshape(logical([1 0 0 0]),size(s))));
            assert(isequal(isinf(b),reshape(logical([0 1 0 0]),size(s))));
            assert(get_default_round_mode()==mode && isequal(b.data,s));
        end
    end
    if any(t=='RC')
        default_round_mode=2;
        standard_reject(@()isfinite(a),'libis:multi:round');
        default_round_mode=old;
    end
end
disp('RECORD PRECISION PASS');
end

function p=get_record_precision(x)
p=multi_mex('get_prec',64,0,x);
end

function precision_reuse()
% Precision must follow the source page, even after a broadcast wraps.
for t='dzrcRC'
    a=multi.from([1 2],t);
    z=cat(4,a,a);
    assert(get_type(z)==t && isequal(size(z),[1 2 1 2]));
    for u='dzrcRC'
        b=multi.from([3 4],u);
        c=[a b];
        assert(get_type(c)==get_type(t,u) && isequal(c,[1 2 3 4]));
    end
end
for t='rcRC'
    for p=[53 113 256 1024]
        a=multi.from(eye(2),t,'Precision',p);
        b=multi.from(2*eye(2),t,'Precision',113);
        e=multi.zeros(0,2,'Type',t,'Precision',p);
        f=multi.zeros(0,2,'Type',t,'Precision',113);
        for z={cat(1,e,f),cat(1,f,e),[a b],[b a]}
            v=z{1};
            assert(get_type(v)==t && v.emptyPrecision==max(p,113));
        end
        x=cat(3,a,b);y=cat(4,b,a);
        z=pagemtimes(x,y);
        assert(isequal(size(z),[2 2 2 2]));
        for i=1:2
            for j=1:2
                expected=x(:,:,i)*y(:,:,1,j);
                actual=z(:,:,i,j);
                assert(isequal(actual.data,expected.data));
            end
        end
    end
end
disp('PRECISION REUSE PASS')
end

function assignment_growth()
% No oversized array is allocated. Check the last whole two-row column.
limit=double(intmax('int32'));
multi.checkShape([2 ceil((limit-1)/2)]);
standard_reject(@()multi.checkShape([2 ceil(limit/2)]),'libis:multi:shape');
for t='dzrcRC'
    for vector={[1 2],[1;2],zeros(1,0),zeros(0,1)}
        a=vector{1}; x=multi.from(a,t);
        for idx={[4 4],[4;4]}
            s=substruct('()',idx);
            y=subsasgn(x,s,[7 9]);
            assert(isequal(y,subsasgn(a,s,[7 9])) && bits(y)==bits(x) && get_type(y)==t);
        end
    end
    for shape={[2 2],[3 2],[1 3],[3 1],[1 1],[0 0],[0 1],[0 3],[3 0], ...
            [2 2 2],[1 1 3],[0 2 3]}
        a=ones(shape{1}); x=multi.from(a,t); old=x;
        j=numel(a)+2;
        for subs={{j+1},{1,j},{0},{[]},{[j j 1]},{[j;j;1]}, ...
                {1,[j j]},{[2;2],1},{[0 j]},{[j 0]},{1,[0 j]},{[1 1],':'}}
            s=substruct('()',subs{1});
            try
                expected=subsasgn(a,s,7);
            catch err
                standard_reject(@()subsasgn(x,s,7),err.identifier);
                continue
            end
            y=subsasgn(x,s,7);
            assert(isequal(size(y),size(expected)) && isequal(y,expected));
            assert(get_type(y)==t && bits(y)==bits(x));
        end
        assert(isequal(x,old) && isequal(size(x),shape{1}));
    end
end
% Keep aliases and the original records, even with overlapping indices.
for t='dzrcRC'
    x=multi.from([1 2 3],t);alias=x;saved=x.data;
    x([1 1 3])=x([3 2 1]);
    assert(isequal(x.data,saved([2 2 1])) && isequal(alias.data,saved));
    for u='dzrcRC'
        b=multi.from(7,u);y=alias;y(2)=b;
        assert(get_type(y)==get_type(t,u) && isequal(y,[1 7 3]));
    end
    if any(t=='rcRC')
        low=multi.from(7,t,'Precision',113);
        a=multi.from([1 2],t,'Precision',256);
        a([1 4])=low;
        assert(isequal(get_prec(a),[113 256 max(256,get_default_prec()) 113]));
        a=multi.from(1,t,'Precision',256);a([1 3])=low;
        assert(isequal(get_prec(a),[113 max(256,get_default_prec()) 113]));
        a=multi.from(reshape(1:24,[2 3 2 2]),t);
        ref=reshape(1:24,[2 3 2 2]);
        for sub={{2,1,2,4},{4,2,1,1},{1,5,2,2},{2,1,5,2}}
            idx=sub{1};a(idx{:})=low;ref(idx{:})=7;
            assert(isequal(a,ref) && isequal(size(a),size(ref)));
        end
    end
end
disp('ASSIGN PASS 36')
disp('GROWTH PASS')
end

function empty_means()
for t='dzrcRC'
    for p=[113 256]
        opts={'Type',t}; expectedBits=53;
        if ~any(t=='dz')
            opts=[opts {'Precision',p}]; expectedBits=p;
        end
        a=multi.zeros([0 0 3],opts{:}); b=multi.zeros([0 2 3],opts{:});
        y=mean(a,1);
        assert(isequal(size(y),[1 0 3]) && isempty(y));
        assert(get_type(y)==t && bits(y)==expectedBits);
        if any(t=='RC')
            standard_reject(@()mean(b,1),'libis:multi:domain');
        else
            z=mean(b,1);
            assert(isequal(size(z),[1 2 3]) && all(isnan(z),'all'));
            assert(get_type(z)==t && bits(z)==expectedBits);
        end
        assert(isequal(size(a),[0 0 3]) && isequal(size(b),[0 2 3]));
        c=multi.zeros([0 2 0 3],opts{:}); saved=c;
        for axes={1,[1 5],5,[1 3],[3 1],[5 3 1]}
            dims=axes{1};
            ref=mean(zeros([0 2 0 3]),dims);
            if ~isempty(ref) && any(t=='RC')
                standard_reject(@()mean(c,dims),'libis:multi:domain');
            else
                z=mean(c,dims);
                assert(isequal(size(z),size(ref)) && all(isnan(z),'all'));
                assert(get_type(z)==t && bits(z)==expectedBits);
            end
            assert(isequal(c,saved) && get_type(c)==t && bits(c)==expectedBits);
        end
        assert(bits(a)==expectedBits && bits(b)==expectedBits);
    end
end
disp('EMPTY MEAN PASS')
end

function axis_bounds()
% Independent bounds on cosh(2), cosh(3), cosh(5). Sum x^(2k)/(2k)!
% through k=80 as rationals. Twice the next term bounds the positive
% tail (successive ratios below 1/2). Pad by 1e-95 for 384-bit import.
lower={'376219569108363145956221347777374610829397355823071160277764334758832358509027272666070530378487e-95', ...
    '1006766199577776584195393603511588983680980371537128667997328097865245327291108664067927570224481e-95', ...
    '7420994852478784444410610804448771402386825858945317206609157532124237417173709007098492929937160e-95'};
upper={'376219569108363145956221347777374610829397355823071160277764334758832358509027272666070530378490e-95', ...
    '1006766199577776584195393603511588983680980371537128667997328097865245327291108664067927570224484e-95', ...
    '7420994852478784444410610804448771402386825858945317206609157532124237417173709007098492929937163e-95'};
old=get_default_prec(); rnd=get_default_round_mode();
restore=onCleanup(@()set_default_prec(old)); %#ok<NASGU>
for p=[113 256]
    set_default_prec(p);
    x=imulti([-5 2 -5 -2 -3 0 3],[ -2 5 2 5 3 0 3]);
    check_distance(x,[2 2 0 0 0 0 3],[5 5 5 5 3 0 3],p);
    saved=x; y=cosh(x);
    lo=imulti0(y); hi=imulti1(y);
    assert(isequal(x,saved) && get_type(y)=='R' && bits(y)==p);
    assert(isequal(lo(3:6),ones(1,4)) && hi(6)==1);
    for k=1:3
        a=multi.from(lower{k},'r','Precision',384);
        b=multi.from(upper{k},'r','Precision',384);
        % Test nonzero minima and maxima independently, including a point.
        low={[1 2],7,[]}; high={[],[5 7],1:4};
        if ~isempty(low{k}),assert(all(lo(low{k})<=a & lo(low{k})>a-2^(8-p)));end
        if ~isempty(high{k}),assert(all(hi(high{k})>=b & hi(high{k})<b+2^(8-p)));end
    end
    for z=[3+4i 4+3i -3+4i -4+3i 3-4i 4-3i -3-4i -4-3i]
        a=min(0,real(z))+1i*min(0,imag(z));
        b=max(0,real(z))+1i*max(0,imag(z));
        check_distance(imulti([a z],[b z]),[0 5],[5 5],p);
    end
    assert(get_default_round_mode()==rnd);
end
disp('AXIS BOUNDS PASS')
end

function check_distance(x,lo,hi,p)
saved=x; y=abs(x); m=imulti_mig(x); M=imulti_mag(x);
assert(get_type(y)=='R' && get_type(m)=='r' && get_type(M)=='r');
assert(bits(y)==p && bits(m)==p && bits(M)==p);
assert(isequal(imulti0(y),lo) && isequal(imulti1(y),hi));
assert(isequal(m,lo) && isequal(M,hi) && isequal(x,saved));
end

function split_factors()
old=get_default_prec(); restore=onCleanup(@()set_default_prec(old)); %#ok<NASGU>
r=get_default_round_mode();
for p=[113 256]
    set_default_prec(p);
    guard=onCleanup(@()set_default_round_mode(r));
    set_default_round_mode(-1); below=multi(17)./5;
    set_default_round_mode(1); above=multi(17)./5;
    clear guard
    assert(above-below==multi(2).^(2-p));
    assert(encloses_ratio(below,above,17,5,p));
    assert(~encloses_ratio(above,above,17,5,p));
    assert(~encloses_ratio(below,below,17,5,p));
    l=imulti([1 4]); w=imulti([1 1],[1.875 1]); saved=w;
    [parent{1:5}]=libis_dht_interval(1,1,l,w);
    mid=[1.4375 1];
    [left{1:5}]=libis_dht_interval(1,1,l,imulti([1 1],mid));
    [right{1:5}]=libis_dht_interval(1,1,l,imulti(mid,[1.875 1]));
    % Exact factors for weights [1 1], expressed as integer ratios.
    num={[5 1;9 5],[1 0;9 1],[5 1;0 8],[5 17 65 0;8 0 0 0],[0 0 0 0;9 36 0 0]};
    den={[2 1;4 2],[1 1;10 1],[2 1;1 5],[2 5 17 1;5 1 1 1],[1 1 1 1;10 85 1 1]};
    for k=1:5
        x=parent{k}; lo=imulti0(x); hi=imulti1(x);
        assert(get_type(x)=='R' && bits(x)==p && isequal(size(x),size(num{k})));
        a=imulti0(left{k}); b=imulti0(right{k});
        assert(all(lo<=a & lo<=b & (lo==a | lo==b),'all'));
        a=imulti1(left{k}); b=imulti1(right{k});
        assert(all(hi>=a & hi>=b & (hi==a | hi==b),'all'));
        assert(encloses_ratio(lo,hi,num{k},den{k},p));
        pad=num{k}==0;
        assert(all(lo(pad)==0 & hi(pad)==0,'all'));
    end
    assert(isequal(w,saved) && isequal(l,[1 4]) && r==get_default_round_mode());
end
disp('EXACT RATIO PASS')
disp('SPLIT FACTORS PASS')
end

function ok=encloses_ratio(lo,hi,n,d,p)
% Multiplying a p-bit endpoint by a positive b-bit integer needs at most p+b bits.
assert(bits(lo)==p && bits(hi)==p && all(d>0 & d==fix(d) & d<=flintmax,'all'));
[~,b]=log2(max(d(:)));
q=p+max(7,b);
a=multi.from(lo,'r','Precision',q).*d;
z=multi.from(hi,'r','Precision',q).*d;
assert(bits(a)==q && bits(z)==q);
ok=all(a<=n & z>=n,'all');
end

function additional_paths()
x=multi([1 2;3 4]);
assert(isequal(double(multi.from(x,'d')),[1 2;3 4]));
z=multi.from(1+2i,'c');
assert(double(multi.from(z,'z'))==1+2i);
for t='rc'
    target='d'; if t=='c', target='z'; end
    for value={'1e500','1e-500'}
        a=multi.from(value{1},t);
        standard_reject(@()multi.from(a,target),'libis:multi:range');
    end
end
assert(norm(multi.zeros(0,1))==0);
assert(abs(double(norm(multi([1 2]),3))-9^(1/3))<1e-12);
v=imulti(2,3).^(-1);
assert(imulti0(v).*3<=1 && imulti1(v).*2>=1);
w=imulti(-1,0).^0.25;
assert(get_type(w)=='C' && multi.containsZero(w));
assert(imulti0(real(w))<=0 && imulti1(real(w))>=sqrt(0.5));
a=multi.from(diag([1+1i 1-1i]),'C');
d=eig_verify(a);
assert(all(imulti0(real(d))<=1 & imulti1(real(d))>=1));
for value=[-1 1]
    assert(any(imulti0(imag(d))<=value & imulti1(imag(d))>=value));
end
s=substruct('()',{1,':'},'.','data');
assert(numArgumentsFromSubscript(x,s,[])==1);
assert(isequal(subsref(x,s),x(1,:).data) && x(1,:).bits()==bits(x));
disp('EXTRA PATHS PASS')
end

function reduction_rounding()
old=get_default_round_mode();
restore=onCleanup(@()set_default_round_mode(old)); %#ok<NASGU>
for t='dzrcRC'
    for p=[113 256]
        set_default_round_mode(0);
        v=reshape(1:24,2,3,4);
        if any(t=='zcC'), v=v+1i; end
        if any(t=='dz')
            x=multi.from(v,t);
        else
            x=multi.from(v,t,'Precision',p);
        end
        if any(t=='RC'), x=x+imulti(-0.25,0.25); end
        original=x;
        for rnd=[-1 0 1]
            set_default_round_mode(rnd);
            if any(t=='dz') && rnd~=0
                standard_reject(@()sum(x,1),'libis:multi:unsupported');
            else
                y=sum(x,[1 3]);
                assert(get_type(y)==t && isequal(size(y),[1 3]));
                if any(t=='RC')
                    assert(isequal(imulti0(y),sum(v-0.25,[1 3])));
                    assert(isequal(imulti1(y),sum(v+0.25,[1 3])));
                else
                    assert(isequal(y,sum(v,[1 3])));
                end
                e=multi.zeros([0 3 2],'like',x);
                assert(isequal(sum(e,1),zeros(1,3,2)) && isempty(sum(e,2)));
            end
            if t~='C'
                assert(isequal(min(x,[],[1 3]),x(1,:,1)));
                assert(isequal(max(x,[],1),x(2,:,:)));
                assert(isequal(size(max(x(:,[],1),[],1)),[1 0]));
            else
                standard_reject(@()min(x,[],1),'libis:multi:unsupported');
            end
            assert(get_default_round_mode()==rnd && isequal(x,original));
        end
    end
end
for p=[113 256]
    set_default_round_mode(0);
    p=max(p,get_default_prec());
    x=multi.from([1;2^(-p)],'r','Precision',p);
    set_default_round_mode(-1); lo=sum(x);
    set_default_round_mode(1); hi=sum(x);
    set_default_round_mode(0);
    assert(lo==1 && hi>lo && bits(lo)==p && bits(hi)==p);
end
disp('REDUCTION ROUNDING PASS')
end

function shape_preflight()
% Use an indeterminate interval to verify shape diagnostics take priority.
for fn={@and,@or}
    standard_reject(@()fn{1}(repmat(imulti(-1,1),1,2),ones(1,3)),'libis:multi:shape');
    assert(isequal(size(fn{1}(multi.zeros(0,2),ones(1,2))),[0 2]));
    standard_reject(@()fn{1}(multi.zeros(0,2),ones(2,2)),'libis:multi:shape');
end
standard_reject(@()repmat(multi.zeros(0,2),[2^31 1]),'libis:multi:shape');
for t='dzrcRC'
    x=multi.zeros(0,0,'Type',t);
    v=multi.from([2;3],t);
    x(:,2)=v;
    assert(isequal(x,[0 2;0 3]) && get_type(x)==t);
    x(:,false(1,2))=[];
    assert(isequal(x,[0 2;0 3]));
    assert(isequal(cat(2,[],x,[]),x));
    assert(isequal(cat(4,x,x),cat(4,double(x),double(x))));
    a=multi.ones([2 2 2],'Type',t);
    a(:,4)=v;
    assert(isequal(a(:,:,2),[1 2;1 3]));
end
for t='dzrcRC'
    v=reshape(1:24,[2 3 4]); x=multi.from(v,t);
    for args={{[2 1 1],logical(mod(1:12,2))},{':',[2 1],2,1},{[],1:3,':'}, ...
            {logical(mod(v,2))},{[1;4;4]},{reshape([1 2 3 4],[2 1 2])}}
        idx=args{1};
        y=x(idx{:}); ref=v(idx{:});
        assert(isequal(y,ref) && isequal(size(y),size(ref)) && get_type(y)==t && bits(y)==bits(x));
    end
    assert(isequal(x(:,end),v(:,end)) && isequal(x(end),v(end)));
    a=multi.zeros(0,0,'Type',t); b=[];
    a(:,:,2)=x(:,:,1); b(:,:,2)=v(:,:,1);
    assert(isequal(a,b) && isequal(x,v));
    assert(isequal(cat(4,x,x),cat(4,v,v)));
end
% Test empty axis limits by dimension only, without creating the array.
standard_reject(@()multi.checkShape([0 2^31]),'libis:multi:shape');
for t='dzrcRC'
    for a={1:6,(1:6).',reshape(1:6,2,3)}
        v=a{1}; x=multi.from(v,t);
        for sub={zeros(0,2),zeros(1,0),[3;1],[1 3],reshape(1:4,[1 2 2]),true(1,3),':'}
            idx=sub{1}; r=v(idx); y=x(idx);
            assert(isequal(size(y),size(r)) && isequal(y,r) && get_type(y)==t);
        end
        for sub={0,7,1.5,NaN}
            idx=sub{1};
            try
                v(idx);
                error('Expected invalid index.');
            catch err
                id=err.identifier;
            end
            assert(~isempty(id));
            standard_reject(@()x(idx),id);
        end
    end
end
disp('INDEX SHAPE PASS')
disp('INDEX PASS')
for op={@min,@max}
    f=op{1};
    for t='dzrcRC'
        v=[1 3;4 2]; a=multi.from(v,t); e=multi.zeros([0 2],'like',a);
        assert(isequal(f(v,e,1),f(v,[],1)));
        if t=='C'
            standard_reject(@()f(a,e,1),'libis:multi:unsupported');
            standard_reject(@()f(a(1,:),e),'libis:multi:unsupported');
            continue
        end
        assert(isequal(f(a,e,1),f(v,[],1)) && isequal(f(a,[],[1 4]),f(v,[],1)));
        assert(isequal(f(a,[],4),a) && isequal(f(a,[],[1 2]),f(v,[],[1 2])));
        assert(isequal(f(a,2),f(v,2)));
        for b={e,zeros(0,2)}
            y=f(a(1,:),b{1});
            assert(isequal(size(y),[0 2]) && get_type(y)==t);
        end
        standard_reject(@()f(a,[]),'libis:multi:shape');
        standard_reject(@()f(a,[],[1 1]),'libis:multi:shape');
        standard_reject(@()f(a,1,1),'libis:multi:shape');
    end
end
disp('EXTREMA PASS')
[ok,out,a,b]=query_compatible_dims([4;1;2],[1 8]);
assert(ok && isequal(out,[4 8 2]) && isequal(a,[4 1 2]) && isequal(b,[1 8 1]));
for t='dzrcRC'
    a=multi.from([1 2],t);
    for u='dzrcRC'
        b=multi.from([1 2],u);
        assert(isequal(a,b) && isequaln(a,b) && ~isequal(a,b.'));
    end
end
assert(~isequal(imulti(1,2),Inf) && ~isequaln(NaN,imulti(1,2)));
disp('CONVERSION PASS')
disp('PREFLIGHT PASS')
for n=[8191 8192 8193]
    a=multi.from(1:n,'r');
    assert(isequal(double(a+multi.from(1,'r')),2:n+1));
end
for t='rcRC'
    lo=multi.from(eye(2),t,'Precision',113);
    hi=multi.from(eye(2),t,'Precision',256);
    x=cat(3,lo,hi);
    y=pagemtimes(x,x);
    for k=1:2
        ref=x(:,:,k)*x(:,:,k);
        assert(isequal(y(:,:,k),ref) && bits(y(:,:,k))==bits(ref));
    end
    assert(isequal(pagemtimes(x(1,1,:),x(1,1,:)),x(1,1,:)));
end
disp('ALIGNED PASS')
end

function nd_arrays()
% Standard shapes, eight axes, empty layout and explicit page operations.
for t='dzrcRC'
    a=reshape(1:24,[2 3 4]);b=reshape(1:90,[3 5 1 6]);
    if any(t=='zcC'), a=a+1i; b=b-2i; end
    x=multi.from(a,t); y=multi.from(b,t);
    v=multi.from(1:6,t);
    w=ipermute(permute(reshape(v,[2 1 3]),[3 1 2]),[3 1 2]);
    u=squeeze(w).';
    assert(isequal(u,reshape(1:6,2,3).') && get_type(u)==t && bits(u)==bits(v));
    assert(isequal(v,1:6) && get_type(v)==t);
    e=multi.zeros([0 2 3],'like',v);
    assert(isequal(sum(e,1),zeros(1,2,3)) && isequal(prod(e,1),ones(1,2,3)));
    if any(t=='RC')
        standard_reject(@()mean(e,1),'libis:multi:domain');
    else
        assert(all(isnan(mean(e,1)),'all'));
    end
    assert(isequal(mean(w,[1 3]),3.5) && get_type(mean(w,[1 3]))==t);
    assert(isequal(w,reshape(1:6,[2 1 3])));
    out=pagemtimes(x,y);
    assert(isequal(size(out),[2 5 4 6]) && get_type(out)==t);
    assert(isequal(out,pagemtimes(a,b)));
    assert(isequal(pagectranspose(x),pagectranspose(a)));
    assert(isequal(out,pagemtimes(pagetranspose(x),'transpose',y,'none')));
    assert(isequal(out,pagemtimes(pagectranspose(x),'ctranspose',y,'none')));
    e=multi.zeros([2 0 3 1 4],'like',x);
    assert(isequal(size(repmat(e,[1 1 2 1 1])),[2 0 6 1 4]));
    assert(isequal(size(e+multi.ones(1,'like',x)),size(e)));
    assert(isequal(size(e.^2),size(e)));
    assert(isequal(size(pagemtimes(e,multi.zeros([0 3 1 2],'like',x))),[2 3 3 2 4]));
    z=pagemtimes(multi.zeros([2 3 0],'like',x),y);
    assert(isequal(size(z),[2 5 0 6]) && get_type(z)==t);
    v=reshape(1:32,[2 1 2 1 2 1 2 2]);
    q=multi.from(v,t);
    assert(isequal(q(v>28),v(v>28)) && q(2,end)==32);
    assert(isequal(sum(q,[3 7]),sum(v,[3 7])));
    assert(isequal(mean(q,[1 5]),mean(v,[1 5])));
    assert(isequal(prod(q,8),prod(v,8)));
    assert(isequal(any(q,4),any(v,4)) && isequal(all(q,[1 3]),all(v,[1 3])));
    if t~='C'
        assert(isequal(min(q,[],[3 7]),min(v,[],[3 7])));
        assert(isequal(max(q,[],8),max(v,[],8)));
    end
    q(:,:,:,:,:,:,:,2)=[];
    assert(isequal(q,v(:,:,:,:,:,:,:,1)));
    q(2,1,2,1,2,1,2,3)=7;
    assert(q(2,1,2,1,2,1,2,3)==7 && q(1,1,1,1,1,1,1,2)==0);
    assert(contains(evalc('disp(q)'), '(:,:,2,1,2,1,2,3)'));
    for u='dzrcRC'
        left=reshape(1:8,[2 1 4]);right=reshape(1:15,[1 3 1 5]);
        l=multi.from(left,t);r=multi.from(right,u);
        w=l+r;
        assert(isequal(size(w),[2 3 4 5]) && get_type(w)==get_type(t,u));
        assert(isequal(w,left+right) && isequal(l.*r,left.*right));
        assert(isequal(l==r,left==right));
    end
end
standard_reject(@()pagemtimes(multi.ones(2,3),multi.ones(2,1)),'libis:multi:shape');
standard_reject(@()pagemtimes(multi.ones(2,2,3),multi.ones(2,2,4)),'libis:multi:shape');
standard_reject(@()query_compatible_dims([0 2],[1 2^31]),'libis:multi:shape');
standard_reject(@()query_compatible_dims([65536 1],[1 65536]),'libis:multi:shape');
assert(~query_compatible_dims([2 0 3],[2 2 3]));
assert(query_compatible_dims([2^31-1 1],[1 1]));
for t='rcRC'
    a=reshape(1:91,[91 1]);b=reshape(1:91,[1 7 13]);
    x=multi.from(a,t,'Precision',113);y=multi.from(b,t,'Precision',113);
    z=x+y;
    assert(isequal(size(z),[91 7 13]) && bits(z)==113 && isequal(double(z),a+b));
    assert(isequal(x==y,a==b));
end
disp('ND ARRAY PASS')
end

function sort_cases()
% Validate the gateway independently of sort.m and recover after rejection.
x=multi([2;1;1]);
args={x.data,1,0,0,0,64};
for k=1:6
    for bad={NaN,0.5,2i,sparse(1),[0 1]}
        v=args;v{k}=bad{1};
        try
            unused=multi_mex('sort_index',64,0,v{:}); %#ok<NASGU>
            error('Invalid sort arguments accepted.');
        catch e
            assert(strcmp(e.identifier,'MATLAB:multi_mex'),e.message);
        end
    end
end
for t='RC'
    iv=multi.from([1 2],t);
    try
        unused=multi_mex('sort_index',64,0,iv.data,2,0,0,1,64); %#ok<NASGU>
        error('Polar interval sort accepted.');
    catch e
        assert(strcmp(e.identifier,'MATLAB:multi_mex'),e.message);
    end
end
assert(isequal(multi_mex('sort_index',64,0,args{:}),[2;3;1]));
for t='rcRC'
    v=reshape(mod(1:420,5),[2 3 7 10]);
    x=multi.from(v,t);
    for dim=[1 2 3 4]
        [b,i]=sort(x,dim,'descend');
        [ref,j]=sort(v,dim,'descend');
        assert(isequal(i,j) && isequal(double(b),ref));
    end
end
for t='dzrcRC'
    v=reshape(mod(1:30,4),[2 5 3]);
    x=multi.from(v,t);
    prior=x.data;
    for dim=[1 2 3 5]
        for dir={'ascend','descend'}
            [b,i]=sort(x,dim,dir{1});
            [ref,j]=sort(v,dim,dir{1});
            assert(isequal(i,j) && isequal(double(b),ref));
            assert(get_type(b)==t && bits(b)==bits(x) && isequal(x.data,prior));
        end
    end
    x=multi.from(zeros(0,3,2),t);
    [b,i]=sort(x);
    assert(isequal(size(i),[0 3 2]) && isequal(size(b),size(i)) && get_type(b)==t);
    [~,i]=sort(multi.from([3 1 3],t),"descend");
    assert(isequal(i,[1 3 2]));
end
for t='dzrc'
    v=[NaN 4 NaN 2 2 Inf];
    for where={'auto','first','last'}
        [b,i]=sort(multi.from(v,t),'descend','MissingPlacement',where{1});
        [ref,j]=sort(v,'descend','MissingPlacement',where{1});
        assert(isequal(i,j) && isequaln(double(b),ref));
    end
end
for t='zc'
    v=[-1 1i 1 -1i 2+1i 2-1i 1i];
    for method={'auto','real','abs'}
        [b,i]=sort(multi.from(v,t),'ComparisonMethod',method{1});
        [ref,j]=sort(v,'ComparisonMethod',method{1});
        assert(isequal(i,j) && isequal(double(b),ref));
    end
end
for p=[113 256]
    v=multi.from('1.00000000000000000000000001','r','Precision',p);
    x=[v multi.from(1,'r','Precision',p) v];
    [b,i]=sort(x);
    assert(isequal(i,[2 1 3]) && isequal(b.data,x.data(i)) && bits(b)==bits(x));
end
x=imulti([1 0 1 1],[4 9 2 2]);
[b,i]=sort(x);
assert(isequal(i,[2 3 4 1]) && isequal(b.data,x.data(i)));
x=imulti([1+2i 1-1i 1-1i 0],[2+3i 2+2i 2+1i 9]);
[b,i]=sort(x);
assert(isequal(i,[4 3 2 1]) && isequal(b.data,x.data(i)));
% Cross run boundaries and check that equal keys retain their order on pages.
for t='dzrcRC'
    v=reshape(mod(1:198,7),[2 33 3]);
    x=multi.from(v,t);
    [b,i]=sort(x,2,'descend');
    [expected,j]=sort(v,2,'descend');
    assert(isequal(double(b),expected) && isequal(i,j) && get_type(b)==t);
    if any(t=='RC')
        standard_reject(@()sort(x,'ComparisonMethod','abs'),'libis:multi:unsupported');
        [b,i]=sort(x,2,'ComparisonMethod','real');
        [expected,j]=sort(v,2);
        assert(isequal(double(b),expected) && isequal(i,j));
    end
    fprintf('SORT TYPE PASS %s\n',t);
end
for t='rc'
    v=[3 -3 Inf NaN -1 1 -Inf 0 NaN];
    if t=='c', v=complex(v,[4 4 0 1 -2 2 0 0 NaN]); end
    for method={'real','abs'}
        opts={'ComparisonMethod',method{1},'MissingPlacement','first'};
        [b,i]=sort(multi.from(v,t),opts{:});
        [expected,j]=sort(v,opts{:});
        assert(isequaln(double(b),expected) && isequal(i,j));
    end
end
disp('SORT PASS')
end

function standard_methods()
% Real equality keeps NaN, shape, signed zero and argument order distinct.
a=multi.from([0 -0 Inf NaN],'d');
assert(~isequal(a,a) && isequaln(a,a));
a=multi.from([0 -0 Inf],'d');
assert(isequal(a,a,[0 0 Inf]) && ~isequal(a,a,transpose(a)));
% Growth across block boundaries must preserve the old column strides.
q=multi.from([1 2;3 4],'r','Precision',113);old=q;
q(8194,2)=5;
assert(isequal(old,q(1:2,:)) && q(8194,2)==5 && q(8194,1)==0);
assert(~any(q(3:8193,:),'all'));
% Both the real and imaginary range checks must reject underflow.
tiny=multi.from('1e-400','r');
standard_reject(@()multi.from(tiny,'d'),'libis:multi:range');
standard_reject(@()multi.from(complex(multi(0),tiny),'z'),'libis:multi:range');
for t='dzrcRC'
    x=multi.from(reshape(1:6,[2 1 3]),t);
    if ~any(t=='dz'), x=multi.from(x,t,'Precision',113); end
    assert(ndims(x)==3 && isempty(x([])) && ~isempty(x));
    y=ipermute(permute(x,[3 1 2]),[3 1 2]);
    assert(isequal(y,x,x(:,:,:)) && isequaln(y,x) && get_type(y)==t);
    assert(isequal(size(squeeze(x)),[2 3]) && isequal(size(reshape(x,[],1)),[6 1]));
    assert(isequal(size(cat(3,x,x)),[2 1 6]));
    e=reshape(x([]),[0 1 3]);
    assert(get_type(e)==t && bits(e)==bits(x));
    assert(all(all(e,1),'all') && ~any(e,'all'));
    assert(isequal(logical(x),true(2,1,3)));
    assert(prod(x,[1 3])==720 && mean(x,'all')==3.5 && sum(x,'all')==21);
    assert(isequal(prod(e,1),ones(1,1,3)));
    for fn={@zeros,@ones,@eye,@rand,@nan,@inf}
        if any(t=='RC') && any(strcmp(func2str(fn{1}),{'nan','inf'}))
            standard_reject(@()fn{1}(2,'like',x),'libis:multi:domain');
        else
            a=fn{1}(2,'like',x);
            assert(get_type(a)==t && bits(a)==bits(x) && isequal(size(a),[2 2]));
        end
    end
    for fn={@prod,@mean,@sum}
        standard_reject(@()fn{1}(x,[1 1]),'libis:multi:shape');
    end
    if any(t=='RC')
        standard_reject(@()mean(e,1),'libis:multi:domain');
    else
        a=nan(1,'like',x);
        assert(~isequal(a,a) && isequaln(a,a) && all(isnan(mean(e,1)),'all'));
    end
end
a=imulti(-1,1);
standard_reject(@()logical(a),'libis:multi:domain');
standard_reject(@()any([0 a]),'libis:multi:domain');
standard_reject(@()all([1 a]),'libis:multi:domain');
assert(~all([0 a]) && any([1 a]));
v=imulti([-1 2],[3 4]);
p=prod(v); m=mean(v);
assert(imulti0(p)<=-4 && imulti1(p)>=12 && imulti0(m)<=0.5 && imulti1(m)>=3.5);
assert(isequal(multi.from(1,'r','Precision',113),multi.from(1,'r','Precision',80)));
assert(~isequal(multi.from('1.00000000000000000001','r','Precision',113),1));
disp('STANDARD PASS')
end

function standard_reject(fn,id)
try
    fn();
catch e
    assert(strcmp(e.identifier,id),e.message);
    return
end
error('Expected rejection %s.',id);
end

function x=too_many(data)
[x,~,~]=multi_mex('eig',128,0,data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

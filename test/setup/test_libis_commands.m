function test_libis_commands(source,profile)
% TEST_LIBIS_COMMANDS Isolated lifecycle checks with a trusted v2 fixture.
%   source is the full source root. profile selects a complete fixed tree.
%   Do not run while another gateway is active.
old=path;env=getenv('PATH');reset=onCleanup(@()path(old));
addpath(fullfile(source,'setup'),'-begin');
scratch=tempname;mkdir(scratch);
cleanup=onCleanup(@()rmdir(scratch,'s'));
new=fullfile(scratch,'共有 folder');local=fullfile(scratch,'private-entry');
plan={'LocalDir',local,'Action','plan'};
apply={'LocalDir',local,'Action','apply'};
p=install_libis(new,plan{:});assert(strcmp(p.root,new) && ~isfolder(new) && ~isfolder(local));
reject(@()install_libis('relative',plan{:}));
reject(@()install_libis(fullfile(scratch,'version'),plan{:}));
reject(@()install_libis(fullfile(scratch,'missing','root'),plan{:}));
reject(@()install_libis(local,plan{:}));
reject(@()install_libis(new,plan{:},'Action','apply'));
reject(@()install_libis(new,plan{:},'OptionNotKnown','yes'));
reject(@()install_libis(new,plan{:},'Scope','shared'));
reject(@()install_libis(new,plan{:},'Work','../x'));
reject(@()install_libis(new,plan{:},'Work','CON'));
assert(~isfolder(local) && ~isfolder(new));
assert(strcmp(p.work,'1.2.0-dev.1'));
reject(@()install_libis(new,plan{:},'Work','1.1.0-dev.0'));
reject(@()install_libis(new,plan{:},'Work','1.2.0-dev.1/..'));
reject(@()install_libis(new,plan{:},'Work','prod1e25'));
reject(@()install_libis(new,plan{:},'Work','1.1.0'));
limit=['1.2.3-dev.' repmat('9',1,38)];
p=install_libis(new,plan{:},'Work',limit);
assert(strcmp(p.work,limit));
for bad={'01.2.3-dev.1','1.02.3-dev.1','1.2.03-dev.1','1.2.3-dev.01',[limit '0']}
    reject(@()install_libis(new,plan{:},'Work',bad{1}));
end
disp('PLAN PASS')
c=load(profile,'-mat');root=fullfile(scratch,'fixture');mkdir(root);
assert(strcmp(libis_shared('versionDir'),'1.1.0'));
reject(@()install_libis(fullfile(scratch,'1.1.0'),plan{:}));
base=fullfile(root,'1.1.0');mkdir(base)
for name={'common.json','COMMON_READY','release.json','READY'}
    copyfile(fullfile(c.location,'1.1.0',name{1}),base);
end
list=jsondecode(fileread(fullfile(base,'release.json')));
for n=reshape(list.names,1,[])
    f=fullfile(base,n{1});if ~isfolder(fileparts(f)),mkdir(fileparts(f));end
    copyfile(fullfile(c.location,'1.1.0',n{1}),f);
end
h=c.approved(1).releaseHash;
reject(@()install_libis(root,apply{:}));
reject(@()install_libis(new,'Mode','attach',apply{:}));
libis_shared('inspect',base,h);
copyfile(fullfile(base,'READY'),fullfile(base,'copy.m'));
reject(@()libis_shared('inspect',base,h));delete(fullfile(base,'copy.m'))
movefile(fullfile(base,'READY'),scratch);
reject(@()libis_shared('inspect',base,h));movefile(fullfile(scratch,'READY'),base);
mkdir(fullfile(root,'1.1.0-dev.99'));
copyfile(fullfile(base,'READY'),fullfile(root,'1.1.0-dev.99','sample.m'));
libis_shared('inspect',base,h);
previous=path;addpath(source,'-begin');
reject(@()libis('start','Profile',profile,'Work','1.1.0-dev.99'));
reject(@()libis('start','Profile',profile,'Target','not-a-target'));
path(previous);
assert(strcmp(env,getenv('PATH')) && isempty(which('multi_mex')));
disp('ISOLATION PASS')
startup=fullfile(scratch,'startup.m');fid=fopen(startup,'w');fprintf(fid,'%% my file\n');fclose(fid);
original=fileread(startup);
mkdir(local);
foreign=fullfile(local,'libis.m');
fid=fopen(foreign,'w');fprintf(fid,'%% unrelated');fclose(fid);
reject(@()install_libis(root,'Mode','attach','Profile',profile,apply{:}));
assert(strcmp(fileread(foreign),'% unrelated'));
delete(foreign);
mkdir(fullfile(scratch,'B'));other=fullfile(scratch,'B','startup.m');
args={'Mode','attach','Profile',profile,'Startup','manual','StartupFile'};
a=install_libis(root,args{:},startup,apply{:});
saved=fileread(startup);record=[a.profile '.startup'];
before=load(record,'-mat');
install_libis(root,args{:},startup,apply{:});
reject(@()install_libis(root,args{:},other,plan{:}));
reject(@()install_libis(root,args{:},other,apply{:}));
assert(~isfile(other) && strcmp(saved,fileread(startup)) && isequal(before,load(record,'-mat')));
movefile(startup,other);
reject(@()uninstall_libis(apply{:}));
movefile(other,startup);
fid=fopen(startup,'a');fprintf(fid,'%s',before.block);fclose(fid);
reject(@()install_libis(root,args{:},startup,apply{:}));
fid=fopen(startup,'w');fprintf(fid,'%s',saved);fclose(fid);
movefile(record,[record '.saved']);
fid=fopen(record,'w');fprintf(fid,'broken');fclose(fid);
reject(@()uninstall_libis(apply{:}));
assert(strcmp(saved,fileread(startup)));
delete(record);mkdir(record);
reject(@()install_libis(root,args{:},startup,apply{:}));
rmdir(record);movefile([record '.saved'],record);
uninstall_libis(apply{:});
install_libis(root,args{:},other,apply{:});uninstall_libis(apply{:});
assert(strcmp(fileread(startup),original) && isempty(fileread(other)));
% Simulate exit after writing a new startup but before committing its record.
file=startup;backup=fullfile(local,'test.startup-backup');
copyfile(file,backup);
beforeHash=libis_shared('hash',local,'test.startup-backup');
priorHash='';nextHash='uncommitted';
fid=fopen(file,'w');fprintf(fid,'%s',saved);fclose(fid);
afterHash=libis_shared('hash',scratch,'startup.m');
journal=[record '.pending'];
save(journal,'file','backup','beforeHash','afterHash','priorHash','nextHash','-mat');
% Bound journals must never be consumed by a different operation or root.
legacy=load(journal,'-mat');
bound=legacy;bound.operation='update/new';bound.location=root;bound.profile=a.profile;
save(journal,'-struct','bound','-mat');
reject(@()install_libis(root,args{:},file,apply{:}));
assert(isequal(load(journal,'-mat'),bound) && strcmp(fileread(file),saved));
bound.operation='install/attach';bound.location=new;
save(journal,'-struct','bound','-mat');
reject(@()install_libis(root,args{:},file,apply{:}));
assert(isequal(load(journal,'-mat'),bound) && strcmp(fileread(file),saved));
bound.location=root;bound.profile=fullfile(local,'other.mat');
save(journal,'-struct','bound','-mat');
reject(@()install_libis(root,args{:},file,apply{:}));
assert(isequal(load(journal,'-mat'),bound) && strcmp(fileread(file),saved));
save(journal,'-struct','legacy','-mat');
disp('JOURNAL IDENTITY PASS')
reject(@()install_libis(root,args{:},file,plan{:}));
assert(isfile(journal) && strcmp(fileread(file),saved));
fid=fopen(file,'a');fprintf(fid,'%% personal edit');fclose(fid);
reject(@()install_libis(root,args{:},file,apply{:}));
assert(isfile(journal) && strcmp(fileread(file),[saved '% personal edit']));
fid=fopen(file,'w');fprintf(fid,'%s',saved);fclose(fid);
install_libis(root,args{:},file,apply{:});
assert(~isfile(journal) && strcmp(fileread(file),saved));
uninstall_libis(apply{:});
assert(strcmp(fileread(file),original));
disp('JOURNAL PASS')
disp('REGISTRATION PASS')
for mode={'manual','auto','direct','none'}
    a=install_libis(root,'Mode','attach','Profile',profile,'Startup',mode{1},'StartupFile',startup,apply{:});
    assert(strcmp(a.state,'attached'));
    if ~strcmp(mode{1},'none')
        assert(count(fileread(startup),'% BEGIN libis-v2')==1);
    end
    if strcmp(mode{1},'auto')
        saved=fileread(startup);
        assert(contains(saved,'libis(''start'');'));
        previous=path;
        eval(saved)
        assert(strcmp(which('libis'),fullfile(local,'libis.m')));
        info=libis('status');
        assert(strcmp(info.version,'1.1.0') && strcmp(info.releaseHash,h));
        assert(isequal(info,libis('start','1.1.0')));
        for invalid={'1.1.0-dev.0','latest','01.1.0','../1.1.0','1.1.0 ','1.1.0-dev.01'}
            reject(@()libis('start',invalid{1}));
        end
        assert(isequal(info,libis("status")));
        key='libisSharedRuntime';current=getappdata(0,key);
        rmappdata(0,key);
        conflict=libis('status');
        assert(strcmp(conflict.state,'conflict'));
        reject(@()libis('stop'));
        setappdata(0,key,current);
        stopped=libis('stop');
        assert(strcmp(stopped.state,'inactive') && isequal(stopped,libis('stop')));
        path(previous);
        fid=fopen(startup,'w');fprintf(fid,'%s',strrep(saved,'libis(''start'');','% edited'));fclose(fid);
        reject(@()uninstall_libis(apply{:}));
        fid=fopen(startup,'w');fprintf(fid,'%s',saved);fclose(fid);
    end
    if strcmp(mode{1},'direct')
        previous=path;
        eval(fileread(startup))
        state=libis('status');
        assert(strcmp(state.releaseHash,h));
        reject(@()uninstall_libis(apply{:}));
        libis('stop');
        state=libis('start','Profile',a.profile);
        assert(strcmp(state.releaseHash,h));
        libis('stop');path(previous);
    end
    b=uninstall_libis(apply{:});assert(strcmp(b.state,'detached'));
    assert(strcmp(fileread(startup),original) && isfile(profile));
    b=uninstall_libis(apply{:});assert(strcmp(b.state,'unchanged'));
end
disp('STARTUP AND DETACH PASS')
assert(strcmp(env,getenv('PATH')) && ~isappdata(0,'libisActiveGateway'));
libis_shared('inspect',base,h);
disp('COMMAND TEST PASS')
end

function reject(f)
try
    f();
catch e
    assert(startsWith(e.identifier,'libis:'),'Unexpected exception: %s %s',e.identifier,e.message)
    return
end
error('libis:test','Operation unexpectedly succeeded.');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

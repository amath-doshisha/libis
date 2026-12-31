function info=libis_manage(cmd,varargin)
% Resolve paths and validate all arguments before creating any files.
home=getenv('HOME');if ispc,home=getenv('USERPROFILE');end
here=fileparts(fileparts(mfilename('fullpath')));
opts=struct('Root','','LocalDir',fullfile(home,'.libis'),'Mode','new',...
    'Work','','Target','','API','R2018a','Action','ask','Startup','none',...
    'StartupFile','','Source','','Profile','','Scope','local','Backup','',...
    'Expected','','Revision','','Required',{{}},'Evidence','','UseActive',false);
if mod(numel(varargin),2)
    switch cmd
        case 'install',opts.Root=varargin{1};
        case 'promote',opts.Work=varargin{1};
        otherwise,error('libis:args','Expected name and value pairs.');
    end
    varargin(1)=[];
end
keys=fieldnames(opts);seen={};
if ~isempty(opts.Root),seen={'Root'};elseif ~isempty(opts.Work),seen={'Work'};end
allowed=struct('install',{{'Mode','Source','Work','Target','API','Profile','Startup','StartupFile','Expected','Required','Revision','UseActive'}},...
    'update',{{'Mode','Source','Work','Target','API','Profile','Expected','Required','Revision','UseActive'}},...
    'promote',{{'Work','Expected','Evidence','Startup','StartupFile'}},...
    'rollback',{{'Backup','Scope','Expected'}},'uninstall',{{}});

for i=1:2:numel(varargin)
    key=keys(strcmpi(keys,varargin{i}));
    assert(isscalar(key) && ~ismember(key{1},seen),'libis:args','Unknown or duplicate option.');
    k=key{1};assert(ismember(k,[{'Root','LocalDir','Action'} allowed.(cmd)]),'libis:args','Incompatible option.');seen{end+1}=k;v=varargin{i+1}; %#ok<AGROW>
    if strcmp(k,'Required')
        assert(iscellstr(v) || isstring(v),'libis:args','Required must list build keys.')
        v=cellstr(v);
    elseif strcmp(k,'UseActive')
        assert(islogical(v) && isscalar(v),'libis:args','Expected logical flag.')
    else
        assert((ischar(v) && isrow(v)) || (isstring(v) && isscalar(v) && ~ismissing(v)),...
            'libis:args','Expected scalar text.')
        v=char(v);
    end
    opts.(k)=v;
end
o=opts;
assert(ismember(o.Action,{'plan','apply','ask'}) && ismember(o.Mode,{'new','attach','migrate','rebuild'}) ...
    && ismember(o.Startup,{'none','auto','direct','manual'}) && ismember(o.Scope,{'local','shared'}) ...
    && ismember(o.API,{'R2017b','R2018a'}),'libis:args','Invalid action, mode, startup, scope or API.');
if ~isempty(o.Work) && ~libis_shared('validWork',o.Work),error('libis:work','Use a development version such as 1.1.0-dev.1.');end
for item={o.Target,o.Backup}
    if ~isempty(item{1}),validKey(item{1});end
end
local=absolute(o.LocalDir,home);
def=['libis-R' version('-release') '-' mexext '.mat'];
profile=fullfile(local,def);
info=struct('action',cmd,'state','cancelled','root','','profile',profile,'work',o.Work,...
    'revision',o.Revision,'releaseHash','','target',o.Target,'api',o.API,'changes',{{}},...
    'backup','','next','');
gui=strcmp(o.Action,'ask') && usejava('desktop') && ~batchStartupOptionUsed;
if isempty(o.Root) && strcmp(cmd,'install')
    assert(gui,'libis:destination','Specify an absolute installation root.');
    [o.Root,o.Mode]=chooseRoot(home);
    if isempty(o.Root),return;end
    if strcmp(o.Mode,'new-draft'),cmd='update';o.Mode='new';end
end
if isempty(o.Root) && strcmp(cmd,'promote') && ~isempty(o.Work)
    pending=fullfile(local,['work-' o.Work '-R' version('-release') '-' mexext '.mat']);
    if isfile(pending)
        cfg=load(pending,'-mat','location');o.Root=cfg.location;
    end
end
profileBefore='';
if isfile(profile)
    profileBefore=startupHash(profile);
    libis_shared('guard',local,profile);
    old=load(profile,'-mat','location','approved');
    assert(isfield(old,'approved') && isfield(old.approved,'format'),'libis:profile','Select a separate local directory for legacy profiles.');
    if isempty(o.Root),o.Root=old.location;end
end
if ~isfile(profile) && strcmp(cmd,'uninstall')
    info.state='unchanged';return
end
root=absolute(o.Root,home);
if isfile(profile) && ~strcmp(cmd,'rollback')
    assert(strcmp(old.location,root),'libis:profile','Use another LocalDir for this installation.');
end
if strcmp(cmd,'rollback') && strcmp(o.Scope,'local') && overlap(root,local)
    error('libis:backup','Use the original root to select a different offline snapshot.')
end
if isempty(o.Source) && isfolder(fullfile(fileparts(here),'src')) && ~strcmp(here,local)
    o.Source=fileparts(here);
elseif isempty(o.Source) && gui && (strcmp(cmd,'update') || (strcmp(cmd,'install') && ismember(o.Mode,{'new','rebuild'})))
    o.Source=uigetdir(pwd,'Select complete source tree');if isequal(o.Source,0),return;end
end
if isempty(o.Source),o.Source=fullfile(here,'no-source');end
src=absolute(o.Source,home);
offline=strcmp(cmd,'uninstall') && startsWith(root,[local filesep 'backups' filesep]);
assert((offline || ~overlap(root,local)) && ~overlap(src,root) && (~overlap(src,local) || strcmp(src,fullfile(here,'no-source'))) && ...
    ~strcmpi(root,home) && ~strcmpi(local,home),'libis:destination','Choose separate source, local and shared directories.');
[~,leaf,x]=fileparts(root);leaf=[leaf x];
assert(isempty(regexp(leaf,'^([0-9]+[.]){2}[0-9]+(-dev[.][0-9]+)?$','once')) && ~strcmpi(leaf,'version') && ~isfile(root) && ~isfile(local),'libis:destination','Select the parent of the numbered release folder.');
base=fullfile(root,libis_shared('versionDir'));
if isempty(o.Work) && ismember(cmd,{'install','update'})
    o.Work=libis_shared('development');
end
work=fullfile(root,o.Work);
draft=fullfile(local,['work-' o.Work '-R' version('-release') '-' mexext '.mat']);
if strcmp(cmd,'promote'),assert(~isempty(o.Work),'libis:work','Specify the development version.');end
if strcmp(cmd,'install') && ismember(o.Mode,{'new','migrate'})
    assert(isfolder(fileparts(root)) && (~isfolder(root) || isempty(children(root))),'libis:destination','New installation requires an empty destination.');
elseif ~strcmp(cmd,'rollback') && ~strcmp(cmd,'uninstall')
    assert(isfolder(base),'libis:destination','Installation not found.');
end
if strcmp(cmd,'rollback')
    if isempty(o.Backup) && gui
        folder=fullfile(local,'backups');ids=children(folder);
        [ix,ok]=listdlg('ListString',ids,'SelectionMode','single');
        if ~ok,return;end
        o.Backup=ids{ix};validKey(o.Backup);
    end
    assert(~isempty(o.Backup),'libis:backup','Specify an approved backup ID.');
end
info.root=root;info.work=o.Work;info.state='planned';
info.changes={cmd,o.Mode,o.Scope,root,local,o.Startup,o.Work,o.Backup,o.Source,o.API};
if gui && (strcmp(o.Mode,'attach') || strcmp(o.Mode,'migrate')) && isempty(o.Profile)
    [n,f]=uigetfile('*.mat','Choose trusted local profile');if isequal(n,0),return;end
    o.Profile=fullfile(f,n);
end
if gui && strcmp(cmd,'promote')
    if isempty(o.Evidence)
        [n,f]=uigetfile('*.json','Select reviewed acceptance report');if isequal(n,0),return;end
        o.Evidence=fullfile(f,n);
    end
    if isempty(o.Expected),o.Expected=fileread(fullfile(work,'READY'));end
    info.changes{end+1}=o.Expected;
end
if isfile(fullfile(base,'READY')),info.releaseHash=fileread(fullfile(base,'READY'));end
if gui && strcmp(o.Mode,'rebuild') && isempty(o.Expected)
    o.Expected=info.releaseHash;
end
if ismember(cmd,{'install','update'}) && ~strcmp(o.Mode,'attach')
    info.next='Build a verified snapshot in a separate working folder.';
    if strcmp(o.Mode,'migrate'),info.next='Copy the approved original without modifying it.';end
end
if ~isempty(o.StartupFile)
    o.StartupFile=absolute(o.StartupFile,home);
    [~,n,ext]=fileparts(o.StartupFile);
    assert(strcmp([n ext],'startup.m') && ~overlap(o.StartupFile,root) && ~overlap(o.StartupFile,local),...
        'libis:startup','Expected an independent startup.m file.');
end
if ~strcmp(o.Startup,'none')
    assert(~isempty(o.StartupFile),'libis:startup','Specify StartupFile.');
end
o.operation=[cmd '/' o.Mode];o.location=root;
journal=[profile '.startup.pending'];
if ~strcmp(o.Action,'apply')
    assert(~isfile(journal) && ~isfolder(journal),'libis:startup','Review interrupted registration: %s',journal);
    if ~strcmp(o.Startup,'none') || strcmp(cmd,'uninstall')
        startupState(local,profile,o.StartupFile,root);
    end
end
if strcmp(o.Action,'plan')
    if isfile(profile) && ismember(cmd,{'install','update'}) && ~strcmp(o.Mode,'attach')
        info.targets=planChanges(src,base,old.approved);
    end
    return
end
if strcmp(o.Action,'ask')
    assert(gui,'libis:args','Batch mode requires Action plan or apply.');
    if ~strcmp(questdlg(strjoin(info.changes,newline),'libis','Apply','Cancel','Cancel'),'Apply')
        info.state='cancelled';return
    end
end
assert(~isappdata(0,'libisSharedRuntime'),'libis:busy','Stop the shared session first.');
if ~isempty(o.Profile)
    o.Profile=absolute(o.Profile,home);
    assert(~overlap(o.Profile,base),'libis:profile','Use trusted local approvals.');
end
if ~isempty(o.Evidence)
    o.Evidence=absolute(o.Evidence,home);
    assert(~overlap(o.Evidence,root),'libis:profile','Keep approval evidence outside the shared tree.');
end
if isfolder(root),libis_shared('guard',root,base);end
if isfolder(root) && ~isempty(o.Work),libis_shared('guard',root,work);end
if isfolder(local)
    for child={profile,draft,fullfile(local,'backups'),fullfile(local,'private')}
        libis_shared('guard',local,child{1});
    end
end
if ~isfolder(local),mkdir(local);end
% One lease covers recovery, validation, publication and final registration.
lockFile=fullfile(local,'.libis-lock');
libis_shared('guard',local,lockFile);
if ~isfile(lockFile)
    fid=fopen(lockFile,'ab');assert(fid>=0,'libis:busy','Cannot create session lock.');
    fclose(fid);
end
lease=libis_shared('exclusive',local,''); %#ok<NASGU>
assert(strcmp(startupHash(profile),profileBefore),'libis:conflict','Profile changed. Review the operation again.');
libis_shared('guard',local,journal);
if isfile(journal) || isfolder(journal)
    assert(strcmp(o.Action,'apply') && ~isappdata(0,'libisActiveGateway') && ...
        ~isfile(fullfile(local,'recovery.mat')) && ~isfolder(fullfile(local,'publishing')),...
        'libis:startup','Review interrupted startup registration: %s',journal);
    recoverStartup(local,profile,o.StartupFile,o);
end
if ~strcmp(o.Startup,'none') || strcmp(cmd,'uninstall')
    startupState(local,profile,o.StartupFile,root);
end
if strcmp(cmd,'uninstall')
    info=detachProfile(info,local,profile,o);
    return
end
if ismember(cmd,{'promote','rollback'}) && strcmp(o.Action,'apply')
    assert(~isfolder(fullfile(local,'publishing')),'libis:conflict','Review interrupted or concurrent update.');
end
if ismember(cmd,{'promote','rollback'}) && ~isempty(o.Backup)
    validKey(o.Backup)
end
if ~strcmp(cmd,'rollback') && isfolder(root)
    libis_shared('guard',root,fullfile(root,libis_shared('versionDir')));
end
switch cmd
    case {'install','update'}
        if strcmp(cmd,'install') && strcmp(o.Mode,'attach')
            assert(~isempty(o.Profile),'libis:profile','Supply an independently verified local profile.');
            c=load(o.Profile,'-mat','approved','location');
            pins=c.approved;
            if ~isempty(o.Expected)
                assert(strcmp(info.releaseHash,o.Expected),'libis:conflict','Remote release not yet available.');
                for n=1:numel(pins)
                    pins(n).format=2;pins(n).work='';pins(n).releaseHash=o.Expected;
                end
            end
            assert(isfield(pins,'format') && all([pins.format]==2) && all(strcmp({pins.work},'')),...
                'libis:profile','Expected a normal version profile.');
            checkPins(root,pins);
            deployTools(here,local);
            saveProfile(profile,root,pins);
            try
                editStartup(local,profile,o,false);
            catch err
                error('libis:startup','Profile saved at %s. Review startup files and retry the same attach. %s',profile,err.message);
            end
            info.state='attached';return
        end
        if isfolder(root)
            existing=children(root);
            assert(~any(strcmpi(o.Work,existing) & ~strcmp(o.Work,existing)),'libis:work','Case collision.');
        end
        if strcmp(o.Mode,'rebuild')
            assert(~isempty(o.Expected),'libis:conflict','Supply the reviewed release hash.');
            if ~isfolder(work),assert(strcmp(o.Expected,info.releaseHash),'libis:conflict','Stale rebuild.');o.Expected='';end
        end
        if isfolder(work)
            assert(~isempty(o.Expected) && strcmp(o.Expected,fileread(fullfile(work,'READY'))),...
                'libis:conflict','Draft exists. Supply Expected or choose another work name.');
        end
        if isfolder(work) && isfile([draft '.state'])
            last=load([draft '.state'],'-mat');
            assert(strcmp(last.baseline,info.releaseHash),'libis:conflict','The base changed during draft preparation.');
            o.Required=union(o.Required,last.required);
        end
        [candidate,pins,cleanup]=buildDraft(src,o,work,draft); %#ok<ASGLU>
        if ~isfolder(root),mkdir(root);end
        if ~isfolder(base),mkdir(base);end
        libis_shared('guard',root,work);
        if isfile(draft)
            prior=load(draft,'-mat','location');
            assert(strcmp(root,prior.location),'libis:profile','Work name belongs to another root.');
        end
        publishTree(candidate,work,local,o.Expected,pins(1).releaseHash);
        checkPins(root,pins);
        deployTools(here,local);
        saveProfile(draft,root,pins);
        baseline=info.releaseHash;
        descriptor=struct('work',o.Work,'base',baseline,'releaseHash',pins(1).releaseHash,...
            'required',{o.Required},'state','pending');
        writeDraft(work,descriptor);
        required=o.Required;
        save([draft '.state'],'baseline','required','-mat');
        info.releaseHash=pins(1).releaseHash;info.profile=draft;
        info.revision=libis_shared('inspect',work,info.releaseHash).revision;
        info.state='pending';info.next='Test the draft and collect acceptance evidence before promotion.';
    case 'promote'
        c=load(draft,'-mat');meta=load([draft '.state'],'-mat');
        assert(strcmp(c.location,root) && strcmp(meta.baseline,info.releaseHash) && ...
            strcmp(c.approved(1).releaseHash,o.Expected),'libis:conflict','Stale promotion.');
        checkPins(root,c.approved);
        verifyEvidence(o,meta.required,c.approved,work);
        assert(~isfile(fullfile(local,'recovery.mat')),'libis:conflict','Review incomplete promotion.');
        info.backup=backup(base,local,profile,info.releaseHash);
        assert(strcmp(fileread(fullfile(work,'READY')),o.Expected),'libis:conflict','Candidate changed.');
        pins=c.approved;
        for i=1:numel(pins),pins(i).work='';end
        activateTree(work,base,local,profile,meta.baseline,pins,info.backup,o);
        info.state='promoted';info.releaseHash=o.Expected;
        info.next='Check synchronization and approve each remaining device independently.';
    case 'rollback'
        folder=fullfile(local,'backups',o.Backup);
        libis_shared('guard',local,folder);
        c=load(fullfile(folder,def),'-mat');
        assert(strcmp(c.location,root),'libis:backup','Backup belongs to another root.');
        checkPins(folder,c.approved);
        if strcmp(o.Scope,'shared')
            assert(~isempty(o.Expected) && strcmp(info.releaseHash,o.Expected),'libis:conflict','Stale rollback.');
            info.backup=backup(base,local,profile,info.releaseHash);
            activateTree(fullfile(folder,libis_shared('versionDir')),base,local,profile,o.Expected,c.approved,info.backup,o);
        else
            root=folder;
            checkPins(root,c.approved);saveProfile(profile,root,c.approved);
        end
        info.root=root;info.state='restored';info.releaseHash=c.approved(1).releaseHash;
end
end

function info=detachProfile(info,local,profile,o)
assert(~isappdata(0,'libisActiveGateway'),'libis:busy','Detach the active gateway first.');
editStartup(local,profile,o,true);
dest=[tempname(local) '.disabled'];
movefile(profile,dest);info.backup=dest;
if ~isfile(fullfile(local,'installed.mat'))
    removed=true;save(fullfile(local,'installed.mat'),'removed');
end
if contains([path pathsep],[local pathsep]),rmpath(local);end
info.state='detached';
end

function [root,mode]=chooseRoot(home)
root='';mode='new';
n=menu('libis','Documents/MATLAB','MATLAB Drive','Choose parent','Existing libis','Cancel');
switch n
    case 1,root=fullfile(home,'Documents','MATLAB','libis');
    case 2
        try,root=fullfile(matlabdrive,'libis');
        catch
            root='';
        end
        if isempty(root),[root,mode]=chooseFolder(false);end
    case {3,4},[root,mode]=chooseFolder(n==4);
end
if ~isempty(root) && isfolder(fullfile(root,libis_shared('versionDir')))
    n=menu(root,'Attach','Rebuild','Update','Cancel');
    choices={'attach','rebuild','new-draft'};
    if n==0 || n>3,root='';else,mode=choices{n};end
end
end

function [root,mode]=chooseFolder(existing)
mode='new';root=uigetdir(pwd,'libis');
if isequal(root,0),root='';return;end
[up,n,x]=fileparts(root);n=[n x];
if strcmpi(n,libis_shared('versionDir'))
    if ~strcmp(questdlg(up,'Use parent?','Yes','Cancel','Cancel'),'Yes'),root='';return;end
    root=up;
elseif ~existing && ~strcmpi(n,'libis'),root=fullfile(root,'libis');
end
if existing,mode='attach';end
end

function targets=planChanges(src,base,pins)
% Compare a local candidate to the pinned source, independent of timestamps.
targets=struct('key',{},'decision',{});
common=jsondecode(fileread(fullfile(base,'common.json')));
assert(strcmp(libis_shared('hash',base,'common.json'),pins(1).common),...
    'libis:conflict','Unapproved base manifest.');
decision='revalidate';
if ~isfile(fullfile(src,'matlab','runtime.sha256'))
    decision='source-required';
elseif ~strcmp(common.inputs,libis_shared('inputs',src,''))
    decision='rebuild';
else
    decision='unchanged';
    for i=1:numel(common.names)
        n=common.names{i};
        if ~isfile(fullfile(src,n)) || ~strcmp(libis_shared('hash',src,n),common.digests{i})
            decision='revalidate';
            if strcmp(n,'matlab/@multi/multi.m'),decision='rebuild';break;end
        end
    end
end
for i=1:numel(pins)
    pin=pins(i);key=strrep(pin.relative(8:end),filesep,'/');
    env=fullfile(base,key,'environment.json');
    assert(strcmp(libis_shared('hash',base,fullfile(key,'environment.json')),pin.record),...
        'libis:conflict','Unexpected environment record.');
    data=jsondecode(fileread(env));
    action=decision;
    if ~strcmp(data.version,version) || ~strcmp(data.arch,computer('arch')) || ...
            ~strcmp(pin.extension,mexext) || ~strcmp(pin.api,data.api)
        action='rebuild';
    end
    for j=1:2
        [folder,n,x]=fileparts(pin.providers{j});
        if ~isfile(pin.providers{j}) || ~strcmp(libis_shared('hash',folder,[n x]),data.hashes{j})
            action='rebuild';
        end
    end
    targets(i)=struct('key',key,'decision',action);
end
end

function writeDraft(work,descriptor)
f=fullfile(work,'draft.json');
assert(~isfile(f),'libis:conflict','Draft metadata exists.');
fid=fopen(f,'wb');assert(fid>=0,'libis:pending','Cannot write draft.');
guard=onCleanup(@()fclose(fid));
data=unicode2native(jsonencode(descriptor),'UTF-8');
assert(fwrite(fid,data,'uint8')==numel(data),'libis:pending','Incomplete draft.');
end

function validKey(s)
assert(~isempty(regexp(s,'^[A-Za-z0-9][A-Za-z0-9_-]{0,47}$','once')) && ...
    isempty(regexpi(s,'^(con|prn|aux|nul|com[1-9]|lpt[1-9])$','once')), ...
    'libis:args','Invalid identifier.');
end

function p=absolute(p,home)
if startsWith(p,'~/'),p=fullfile(home,p(3:end));end
assert(~isempty(p) && ~contains(p,pathsep) && isempty(regexp(p,'[\x00-\x1f*?]','once')) && ...
    ((ispc && ~isempty(regexp(p,'^[a-zA-Z]:[\\/]','once'))) || (~ispc && startsWith(p,'/'))),...
    'libis:destination','Expected an absolute path.');
if ispc
    p=char(System.IO.Path.GetFullPath(p));
else
    p=char(java.io.File(p).toPath().toAbsolutePath().normalize().toString());
end
while numel(p)>3 && endsWith(p,filesep),p(end)=[];end
assert(~strcmp(fileparts(p),p),'libis:destination','Filesystem root is not allowed.');
parent=fileparts(p);
while ~isfolder(parent)
    up=fileparts(parent);assert(~strcmp(up,parent),'libis:destination','Unavailable volume.');parent=up;
end
if ~ispc
    p=[char(java.io.File(parent).getCanonicalPath()) p(numel(parent)+1:end)];
    parent=char(java.io.File(parent).getCanonicalPath());
end
libis_shared('guard',parent,p);
end

function y=overlap(a,b)
a=[a filesep];b=[b filesep];y=startsWith(a,b,'IgnoreCase',true) || startsWith(b,a,'IgnoreCase',true);
end

function names=children(folder)
items=dir(folder);
names=setdiff({items.name},{'.','..','.DS_Store','.MATLABDriveTag'});
end

function checkPins(root,pins)
assert(~isempty(pins),'libis:profile','Missing approvals.');
for p=reshape(pins,1,[])
    libis_shared('status',root,p,p.target,p.api);
end
end

function saveProfile(file,location,approved)
tmp=[tempname(fileparts(file)) '.mat'];
save(tmp,'location','approved','-mat');
if isfile(file),copyfile(file,[tempname(fileparts(file)) '.previous']);end
movefile(tmp,file,'f');
end

function deployTools(here,local)
if strcmp(here,local),return;end
files={'libis.m','libis_shared.m','install_libis.m','update_libis.m',...
    'promote_libis.m','rollback_libis.m','uninstall_libis.m','private/libis_manage.m'};
for i=1:numel(files)
    inputs{i}=fullfile(here,files{i}); %#ok<AGROW>
    if strcmp(files{i},'libis.m') && isfile(fullfile(here,'libis_activate.m'))
        inputs{i}=fullfile(fileparts(here),'libis.m');
    end
    src=inputs{i};to=fullfile(local,files{i});
    libis_shared('guard',local,to);
    assert(isfile(src) && (~isfile(to) || strcmp(fileread(src),fileread(to))),...
        'libis:conflict','Use a fresh LocalDir. Conflicting launcher: %s',to)
end
if ~isfolder(fullfile(local,'private')),mkdir(fullfile(local,'private'));end
for i=1:numel(files)
    to=fullfile(local,files{i});
    if ~isfile(to),copyfile(inputs{i},to);end
end
end

function [candidate,pins,cleanup]=buildDraft(src,o,work,draft)
tmp=tempname;mkdir(tmp);cleanup=onCleanup(@()rmdir(tmp,'s'));
candidate=fullfile(tmp,'candidate');
if strcmp(o.Mode,'migrate')
    c=load(o.Profile,'-mat');checkPins(c.location,c.approved);
    pins=c.approved;
    assert(~isfield(pins,'format') && all(strcmp({pins.generation},pins(1).generation)),'libis:profile','Expected a single legacy source generation.');
    old=fullfile(c.location,'versions',pins(1).generation);
    flatten(old,candidate);
    revision=pins(1).generation;
else
    assert(isfile(fullfile(src,'matlab','make.m')) && isfile(fullfile(src,'src','sources.txt')),...
        'libis:source','Select a complete source tree.');
    if o.UseActive
        assert(isappdata(0,'libisActiveGateway') && ...
            strcmp(which('libis_doctor'),fullfile(src,'matlab','bin','libis_doctor.m')), ...
            'libis:source','Activate the requested source build first.');
    else
        previous=path;reset=onCleanup(@()path(previous));
        addpath(fullfile(src,'matlab'),fullfile(src,'matlab','bin'),'-begin')
        assert(strcmp(which('make'),fullfile(src,'matlab','make.m')),'libis:shadow','Unexpected make.');
        assert(~overlap(src,work),'libis:source','Use an isolated source checkout.');
        make(o.API,['R' version('-release')]);
    end
    detach=onCleanup(@()libis_unsetup());
    target=o.Target;
    if isempty(target)
        if ismac,target='appleclang';elseif ispc,target='msvc';else,target='gcc';end
    end
    % The active source may differ from the locally installed launcher.
    pin=libis_shared('publish',tmp,o.Work,target,o.API,src);
    clear detach
    if ~o.UseActive,clear reset;end
    old=fullfile(tmp,'versions',o.Work);
    revision=o.Revision;
    if isempty(revision),revision=jsondecode(fileread(fullfile(old,'common.json'))).inputs;end
    if isfolder(work)
        libis_shared('inspect',work,o.Expected);
        assert(strcmp(fileread(fullfile(work,'COMMON_READY')),pin.common),'libis:conflict','Different build inputs.');
        copyfile(work,candidate);
        if isfile(fullfile(candidate,'draft.json')),delete(fullfile(candidate,'draft.json'));end
        delete(fullfile(candidate,'READY'));delete(fullfile(candidate,'release.json'));
        if isfile(draft)
            c=load(draft,'-mat');pins=c.approved;
            pins(strcmp({pins.relative},pin.relative))=[];
            pin.work=o.Work;pin.format=2;pin.releaseHash='';
            pins=[pins pin];
        else
            pins=pin;
        end
        dest=fullfile(candidate,pin.relative(8:end));
        if isfolder(dest),rmdir(dest,'s');end
        mkdir(dest);copyfile(fullfile(old,pin.relative,'*'),dest);
    else
        flatten(old,candidate);pins=pin;
    end
end
hash=libis_shared('seal',candidate,revision);
for i=1:numel(pins)
    pins(i).format=2;pins(i).releaseHash=hash;pins(i).work=o.Work;
end
end

function flatten(old,candidate)
mkdir(candidate);
copyfile(fullfile(old,'matlab','*'),candidate);
for file={'samples','test','common.json','COMMON_READY'}
    copyfile(fullfile(old,file{1}),fullfile(candidate,file{1}));
end
end

function verifyEvidence(o,required,pins,work)
assert(isfile(o.Evidence),'libis:pending','Provide the reviewed local acceptance report.');
e=jsondecode(fileread(o.Evidence));
assert(strcmp(e.releaseHash,o.Expected) && isequal(e.approved,true),'libis:pending','Approval missing.');
required=union(required,cellfun(@(p)strrep(p(8:end),filesep,'/'),{pins.relative},'UniformOutput',false));
list=libis_shared('inspect',work,o.Expected);
for n=reshape(list.names,1,[])
    if endsWith(n{1},'/environment.json')
        required=union(required,{fileparts(n{1})});
    end
end
for i=1:numel(required)
    key=required{i};
    assert(~isempty(regexp(key,'^bin/R[0-9]{4}[ab]/mex\w+/[\w-]+/R201[78][ab]$','once')),'libis:args','Invalid build key.');
    j=find(strcmp({e.results.key},key));
    assert(isscalar(j) && isequal(e.results(j).stages(:)',1:17) && ...
        strcmp(e.results(j).record,fileread(fullfile(work,key,'READY'))),'libis:pending','Missing acceptance: %s',key);
end
end

function bytes=treeSize(base)
manifest=jsondecode(fileread(fullfile(base,'release.json')));
bytes=sum(double(manifest.sizes))+1024*1024;
end

function ensureSpace(folder,bytes)
if ispc
    drive=System.IO.DriveInfo(System.IO.Path.GetPathRoot(folder));
    free=double(drive.AvailableFreeSpace);
else
    free=double(java.io.File(folder).getUsableSpace());
end
assert(free>=bytes,'libis:space','Insufficient space: %s',folder);
end

function id=backup(base,local,profile,h)
id='';
if isempty(h),return;end
libis_shared('inspect',base,h);
ensureSpace(local,treeSize(base));
c=load(profile,'-mat');
assert(strcmp(c.approved(1).releaseHash,h),'libis:backup','Current profile does not match installed release.');
parent=fullfile(local,'backups');
if ~isfolder(parent),mkdir(parent);end
folder=tempname(parent);[~,id]=fileparts(folder);
mkdir(folder);copyfile(profile,folder);
copyTreeTools(local,folder);
copyTree(base,fullfile(folder,libis_shared('versionDir')));
checkPins(folder,c.approved);
end

function copyTreeTools(src,dst)
for n={'libis_shared.m','libis.m'}
    f=fullfile(src,n{1});
    if isfile(f),copyfile(f,dst);end
end
end

function copyTree(src,dst)
mkdir(dst)
names=children(src);
for i=1:numel(names)
    copyfile(fullfile(src,names{i}),fullfile(dst,names{i}));
end
end

function activateTree(src,base,local,profile,expected,pins,id,o)
journal=fullfile(local,'recovery.mat');
assert(~isfile(journal),'libis:conflict','Existing recovery record.');
root=fileparts(base);h=pins(1).releaseHash;
save(journal,'id','root','h','expected');
changed=false;
try
    publishTree(src,base,local,expected,h);
    changed=true;
    checkPins(root,pins);
    saveProfile(profile,root,pins);
    editStartup(local,profile,o,false);
    delete(journal);
catch err
    if changed
        if ~isempty(id)
            b=fullfile(local,'backups',id);
            publishTree(fullfile(b,libis_shared('versionDir')),base,local,h,expected);
            [~,n,x]=fileparts(profile);
            copyfile(fullfile(b,[n x]),profile,'f');
        else
            % Keep the candidate for diagnosis but revoke initial activation.
            if isfile(fullfile(base,'READY')),movefile(fullfile(base,'READY'),[tempname(local) '.held']);end
            if isfile(profile),movefile(profile,[tempname(local) '.held']);end
        end
    end
    if ~changed && ~isempty(expected)
        libis_shared('inspect',base,expected);
    end
    delete(journal);
    rethrow(err)
end
end

function publishTree(src,dst,local,expected,h)
% Move aside only inventoried entries. The normal work subtree stays put.
libis_shared('inspect',src,h);
[ok,msg,id]=mkdir(fullfile(local,'publishing'));
assert(ok && isempty(id),'libis:conflict','Publication busy or interrupted: %s',msg);
unlock=onCleanup(@()rmdir(fullfile(local,'publishing')));
if ~isfolder(dst),mkdir(dst);end
before=children(dst);
if ~isempty(expected)
    ensureSpace(local,treeSize(dst));
end
ensureSpace(dst,treeSize(src));
if isempty(expected)
    assert(isempty(before),'libis:conflict','Destination is not empty.');
else
    libis_shared('inspect',dst,expected);
end
hold=tempname(local);mkdir(hold);
journal=fullfile(hold,'transaction.mat');
save(journal,'src','dst','expected','h');
prior=fullfile(hold,'prior');mkdir(prior);
before=[intersect(before,{'READY'}) setdiff(before,{'READY'})];
names=[setdiff(children(src),{'READY','draft.json'}) {'READY'}];
moved={};written={};
try
    for k=1:numel(before)
        key=before{k};
        movefile(fullfile(dst,key),fullfile(prior,key));
        moved{end+1}=key; %#ok<AGROW>
    end
    for k=1:numel(names)
        key=names{k};out=fullfile(dst,key);
        assert(~isfile(out) && ~isfolder(out),'libis:conflict','Unexpected entry: %s',out)
        copyfile(fullfile(src,key),out);
        written{end+1}=key; %#ok<AGROW>
    end
    libis_shared('inspect',dst,h);
catch err
    failed=fullfile(hold,'failed');mkdir(failed);
    for k=numel(written):-1:1
        key=written{k};
        movefile(fullfile(dst,key),fullfile(failed,key));
    end
    for k=numel(moved):-1:1
        key=moved{k};
        movefile(fullfile(prior,key),fullfile(dst,key));
    end
    rethrow(err)
end
delete(journal);
end

function ok=knownBlock(local,text)
ok=any(strcmp(text,{startupBlock(local,'manual'),startupBlock(local,'auto')}));
end

function block=startupBlock(local,mode)
    line=sprintf('addpath(''%s'',''-begin'')',strrep(local,'''',''''''));
    if ismember(mode,{'auto','direct'})
        line=sprintf(['if ~strcmp(getenv(''LIBIS_SKIP_STARTUP''),''1'')\ntry\n%s\n' ...
            'assert(strcmp(which(''libis''),''%s''),''libis:shadow'',''Unexpected launcher.'');\n' ...
            'libis(''start'');\ncatch libisStartupError\nwarning(''libis:startup'',''%%s'',libisStartupError.message);\n' ...
            'clear libisStartupError\nend\nend'],line,strrep(fullfile(local,'libis.m'),'''',''''''));
    end
    block=sprintf('\n%% BEGIN libis-v2\n%s\n%% END libis-v2\n',line);
end

function [file,content,prior]=startupState(local,profile,file,root)
% The profile owns at most one startup block, even when the new file is empty.
record=[profile '.startup'];prior='';content='';
if isfolder(local),libis_shared('guard',local,record);end
assert(~isfolder(record),'libis:startup','Invalid startup record: %s',record);
if isfile(record)
    try
        rec=load(record,'-mat');
    catch
        error('libis:startup','Unreadable startup record: %s',record);
    end
    assert(isfield(rec,'file') && ischar(rec.file) && isrow(rec.file) && ...
        isfield(rec,'block') && ischar(rec.block) && isrow(rec.block) && ...
        knownBlock(local,rec.block),...
        'libis:startup','Invalid startup record: %s',record);
    assert(isempty(file) || strcmp(file,rec.file),'libis:startup',...
        'Detach the registered startup file before selecting another: %s',rec.file);
    file=rec.file;prior=rec.block;
    assert(isfile(file),'libis:startup','Registered startup missing: %s',file);
end
if isempty(file),return;end
[parent,n,ext]=fileparts(file);
assert(strcmp([n ext],'startup.m') && isfolder(parent) && ~isfolder(file) && ~overlap(file,local) && ~overlap(file,root),...
    'libis:startup','Expected an independent startup.m file.');
libis_shared('guard',parent,file);
if isfile(file),content=fileread(file);end
if ~isempty(prior)
    assert(count(content,prior)==1,'libis:startup','Startup block missing or duplicated.');
end
assert(count(content,'% BEGIN libis-v2')==~isempty(prior) && ...
    count(content,'% END libis-v2')==~isempty(prior) && ~contains(content,'% libis begin'),...
    'libis:startup','Startup already managed or edited.');
end

function editStartup(local,profile,o,remove)
if ~remove && strcmp(o.Startup,'none'),return;end
record=[profile '.startup'];
[file,content,prior]=startupState(local,profile,o.StartupFile,o.location);
if remove && isempty(prior),return;end
block='';
if ~remove,block=startupBlock(local,o.Startup);end
if strcmp(block,prior),return;end
if isempty(prior),replacement=[content block];else,replacement=strrep(content,prior,block);end
backup=[tempname(local) '.startup-backup'];existed=isfile(file);
if existed,copyfile(file,backup);else,backup='';end
beforeHash=startupHash(file);
priorHash=startupHash(record);
tmp=tempname(fileparts(file));staged=[tempname(local) '.mat'];
cleanup=onCleanup(@()discardStartupTemps(tmp,staged));
if ~remove
    try
        save(staged,'block','file','-mat');
    catch err
        error('libis:startup','Cannot stage %s. Startup unchanged. %s',record,err.message);
    end
end
fid=fopen(tmp,'wb');
assert(fid>=0,'libis:startup','Cannot write startup.');
closeFile=onCleanup(@()fclose(fid));
bytes=unicode2native(replacement,'UTF-8');
assert(fwrite(fid,bytes,'uint8')==numel(bytes),'libis:startup','Incomplete write.');
clear closeFile
[~,current,registered]=startupState(local,profile,file,o.location);
assert(isfile(file)==existed && strcmp(current,content) && strcmp(registered,prior),...
    'libis:startup','Startup changed while preparing registration.');
journal=[record '.pending'];
afterHash=startupHash(tmp);nextHash=startupHash(staged);
assert(~isfile(journal) && ~isfolder(journal),'libis:startup','Pending registration: %s',journal);
if existed,assert(strcmp(startupHash(backup),beforeHash),'libis:startup','Backup changed.');end
operation=o.operation;location=o.location;
save(journal,'file','backup','beforeHash','afterHash','priorHash','nextHash','operation','location','profile','-mat');
journalHash=startupHash(journal);
try
    assert(strcmp(startupHash(file),beforeHash) && strcmp(startupHash(record),priorHash),...
        'libis:startup','Startup changed before replacement.');
    movefile(tmp,file,'f');
    assert(strcmp(startupHash(file),afterHash) && strcmp(startupHash(record),priorHash),...
        'libis:startup','Startup changed before updating its record.');
    if remove,delete(record);assert(~isfile(record));else,movefile(staged,record,'f');end
catch err
    recoverStartup(local,profile,file,o,journalHash);
    error('libis:startup','Registration failed. Inspect %s and %s. %s',file,record,err.message);
end
recoverStartup(local,profile,file,o,journalHash);
end

function value=startupHash(file)
[parent,n,x]=fileparts(file);
libis_shared('guard',parent,file);
assert(~isfolder(file),'libis:startup','Unexpected folder: %s',file);
value='';
if isfile(file)
    item=dir(file);
    if item.bytes==0,value='empty-file';else,value=libis_shared('hash',parent,[n x]);end
end
end

function recoverStartup(local,profile,requested,o,journalHash)
% Only roll back a body-only change when the old registration is still intact.
record=[profile '.startup'];journal=[record '.pending'];
try
    libis_shared('guard',local,journal);
    if nargin<5,journalHash=startupHash(journal);end
    assert(strcmp(startupHash(journal),journalHash));
    j=load(journal,'-mat');
    if any(isfield(j,{'operation','location','profile'}))
        assert(strcmp(j.operation,o.operation) && strcmp(j.location,o.location) && strcmp(j.profile,profile));
    else
        % Old records carry no operation. Require an explicit matching attach or detach.
        assert((strcmp(o.operation,'install/attach') && ~isempty(requested) && ~isempty(j.nextHash)) || ...
            (startsWith(o.operation,'uninstall/') && isempty(j.nextHash)));
    end
    [parent,n,x]=fileparts(j.file);
    assert(strcmp([n x],'startup.m') && ~overlap(j.file,local) && ~overlap(j.file,o.location));
    if isempty(requested)
        assert(~isempty(j.priorHash));
        if isfile(record)
            old=load(record,'-mat','file');assert(strcmp(old.file,j.file));
        else
            assert(isempty(j.nextHash) && strcmp(startupHash(j.file),j.afterHash));
        end
    else
        assert(strcmp(requested,j.file));
    end
    body=startupHash(j.file);meta=startupHash(record);
    if strcmp(body,j.afterHash) && strcmp(meta,j.nextHash)
        % Both writes completed before the journal could be removed.
    elseif strcmp(meta,j.priorHash)
        if ~strcmp(body,j.beforeHash)
            assert(strcmp(body,j.afterHash) && ~isempty(body));
            if isempty(j.beforeHash)
                assert(isempty(j.backup) && isempty(meta));
                text=fileread(j.file);
                assert(knownBlock(local,text));
                assert(strcmp(startupHash(j.file),body) && strcmp(startupHash(record),meta));
                assert(strcmp(startupHash(journal),journalHash));
                delete(j.file);
            else
                assert(strcmp(fileparts(j.backup),local) && endsWith(j.backup,'.startup-backup'));
                assert(strcmp(startupHash(j.backup),j.beforeHash));
                tmp=tempname(parent);
                cleanup=onCleanup(@()discardStartupTemps(tmp,'')); %#ok<NASGU>
                copyfile(j.backup,tmp);
                assert(strcmp(startupHash(tmp),j.beforeHash) && strcmp(startupHash(j.file),body) && ...
                    strcmp(startupHash(record),meta));
                assert(strcmp(startupHash(journal),journalHash));
                movefile(tmp,j.file,'f');
            end
            assert(strcmp(startupHash(j.file),j.beforeHash));
        end
    else
        error('Registration changed.');
    end
    assert(strcmp(startupHash(journal),journalHash));
    delete(journal);assert(~isfile(journal));
catch err
    error('libis:startup','Preserve startup.m, backups and %s for review. %s',journal,err.message);
end
end

function discardStartupTemps(tmp,staged)
if isfile(tmp),delete(tmp);end
if ~isempty(staged) && isfile(staged),delete(staged);end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

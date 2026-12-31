function result=libis_shared(action,root,selection,target,api,sourceRoot)
% LIBIS_SHARED  Publish or start a private, verified libis runtime.
%   pin=libis_shared('publish',root,generation,target,api) uses the active,
%   tested source build. Keep pin on this computer, outside the sync tree.
%   libis_shared('start',root,pins[,target[,api]]) selects an approved build.
%   info=libis_shared('status',root,pins[,target[,api]]) verifies without loading.
%   libis_shared('profile',root,pin,localFile) saves a new machine-local MAT file.
%   libis_shared('start',localFile) uses it after a restart. Keep it private.
%   libis_shared('stop') detaches the active session. No startup files are edited.
%   root is an existing absolute directory. Use one generation per source
%   revision, one writer per target/API, and a fresh session to change versions.
%   A local checkout with this function is required. Do not add the sync tree
%   to the MATLAB path. An activation uses a verified private snapshot.
if strcmp(action,'versionDir'),result=versionDir();return;end
if strcmp(action,'development'),result='1.2.0-dev.1';return;end
if strcmp(action,'validWork'),result=validWork(root);return;end
key='libisSharedRuntime';
if strcmp(action,'stop')
    if isappdata(0,key)
        state=getappdata(0,key);
        assert(strcmp(which('multi_mex'),state.file) && strcmp(which('libis_unsetup'),fullfile(state.folder,'matlab','bin','libis_unsetup.m')), ...
            'libis:shadow','Restart MATLAB to detach the previous installation.');
        assert(~mislocked('multi_mex'),'libis:busy','Gateway is locked.');
        libis_unsetup;
        rmappdata(0,key);
        if isappdata(0,'libisProfileLease'),rmappdata(0,'libisProfileLease');end
        setappdata(0,'libisCleanupPending',state.folder);
        discard(state.folder);
        if ~isfolder(state.folder),rmappdata(0,'libisCleanupPending');end
    end
    result=[];
    return
end
profile='';
if nargin==6 && strcmp(action,'start'),profile=char(sourceRoot);end
if nargin==2 && ismember(string(action),["start","status"])
    profile=char(root);
    cfg=load(char(root),'-mat','location','approved');
    root=cfg.location;
    selection=cfg.approved;
end
assert((ispc || usejava('jvm')) && exist('selection','var'),'libis:shared','Specify root and selection (JVM required on Unix).');
if nargin<4,target='';end
if nargin<5,api='';end
root=char(root);
assert(isfolder(root) && startsWith(root,filesep) || ispc && isfolder(root) && ...
    ~isempty(regexp(root,'^[a-zA-Z]:[\\/]','once')),'libis:shared','Supply an existing absolute folder.');
root=canonical(root);
src=fileparts(fileparts(mfilename('fullpath')));
if strcmp(action,'exclusive')
    result=profileLease(root,true);return
elseif strcmp(action,'guard')
    checkPath(root,char(selection));result=true;return
elseif strcmp(action,'inputs')
    result=inputHash(root);return
elseif strcmp(action,'seal')
    % Only seal a private staging area, never an untrusted sync destination.
    files=flatInventory(root,'');
    list=inventory(root,files);
    list.format=2;
    list.revision=char(selection);
    list.inputs=jsondecode(fileread(fullfile(root,'common.json'))).inputs;
    bytes=unicode2native(jsonencode(list),'UTF-8');
    result=sha(bytes);
    writeNew(fullfile(root,'release.json'),bytes)
    writeNew(fullfile(root,'READY'),uint8(result))
    return
elseif strcmp(action,'inspect')
    result=checkRelease(root,char(selection));
    return
elseif strcmp(action,'hash')
    result=digest(fullfile(root,char(selection)));
    return
end
if strcmp(action,'publish')
    if nargin==6,src=canonical(sourceRoot);end
    result=publishBuild(src,root,char(selection),char(target),char(api));
    return
end
if strcmp(action,'profile')
    % Pins come from a local build, never from the synchronized tree.
    destination=char(target);
    assert(endsWith(destination,'.mat') && ~isfile(destination) && ...
        isfolder(fileparts(destination)) && ~startsWith(canonical(destination),[root filesep],'IgnoreCase',true), ...
        'libis:profile','Choose a new local .mat file outside the sync tree.');
    for item=reshape(selection,1,[])
        libis_shared('status',root,item);
    end
    location=root;
    approved=selection;
    tmp=[tempname '.mat'];
    cleanup=onCleanup(@()delete(tmp));
    save(tmp,'location','approved','-mat');
    writeNew(destination,read(tmp));
    result=destination;
    return
end
assert(ismember(string(action),["status","start"]),'libis:shared','Unknown action.');
pin=selectBuild(selection,target,api);
base=fullfile(root,'versions',pin.generation);
flat=isfield(pin,'format') && isequal(pin.format,2);
if flat
    if strcmp(action,'start') && ~isempty(profile)
        folder=fileparts(profile);
        if isempty(folder),folder=pwd;end
        if isfile(fullfile(folder,'.libis-lock'))
            lease=profileLease(folder,false);
            current=load(profile,'-mat','approved','location');
            assert(strcmp(canonical(current.location),root) && isequal(current.approved,selection),...
                'libis:approval','Profile changed during startup.');
        end
    end
    base=fullfile(root,versionDir());
    if isfield(pin,'versionName')
        assert(~isempty(regexp(pin.versionName,'^[0-9]+[.][0-9]+[.][0-9]+$','once')),'libis:profile','Invalid release.');
        base=fullfile(root,pin.versionName);
    end
    if ~isempty(pin.work)
        assert(~isempty(regexp(pin.work,'^[0-9]+[.][0-9]+[.][0-9]+-dev[.][1-9][0-9]*$','once')),'libis:work','Invalid development version.');
        base=fullfile(root,pin.work);
    end
    checkPath(root,base);
    checkRelease(base,pin.releaseHash);
    location=fullfile(base,flatName(pin.relative));
else
    location=fullfile(base,pin.relative);
end
checkPath(root,location);
manifest=verifySet(base,'common.json','COMMON_READY',pin.common,flat);
record=verifySet(location,'environment.json','READY',pin.record);
assert(strcmp(record.common,pin.common) && strcmp(record.version,version) && ...
    strcmp(record.arch,computer('arch')) && strcmp(record.api,pin.api) && ...
    strcmp(record.target,pin.target),'libis:rebuild','Environment changed. Revalidate or rebuild.');
for k=1:2
    assert(strcmp(digest(pin.providers{k}),record.hashes{k}),'libis:rebuild','Changed GMP or MPFR.');
end
if strcmp(action,'status')
    result=record;
    result.decision='ready';
    if flat
        return % A fixed profile approves an independent, immutable snapshot.
    elseif isfile(fullfile(src,'src','sources.txt')) && ~strcmp(inputHash(src),manifest.inputs)
        result.decision='rebuild';
    elseif isfile(fullfile(src,'matlab','runtime.sha256')) && ...
            ~strcmp(digest(fullfile(src,'matlab','runtime.sha256')),manifest.digests{1})
        result.decision='revalidate';
    end
    return
end
assert(~isappdata(0,'libisActiveGateway') && ~isappdata(0,key) && ...
    isempty(which('multi_mex')) && isempty(which('multi')), ...
    'libis:shadow','Detach the existing installation before activation.');
previous=path;
folder=tempname;
mkdir(folder);
try
    dest=fullfile(folder,pin.relative);
    transfer(base,folder,manifest,flat);
    transfer(location,dest,record);
    assert(strcmp(fileread(fullfile(base,'COMMON_READY')),pin.common) && ...
        strcmp(fileread(fullfile(location,'READY')),pin.record) && ...
        strcmp(digest(fullfile(base,'common.json')),pin.common) && ...
        strcmp(digest(fullfile(location,'environment.json')),pin.record), ...
        'libis:conflict','Records changed during transfer.');
    if flat,checkRelease(base,pin.releaseHash);end
    if record.links
        deps=fullfile(dest,'libis-deps');
        mkdir(deps);
        names={'libgmp.so.10','libmpfr.so.6'};
        if ismac,names={'libgmp.10.dylib','libmpfr.6.dylib'};end
        for k=1:2
            java.nio.file.Files.createSymbolicLink(java.io.File(fullfile(deps,names{k})).toPath(), ...
                java.io.File(pin.providers{k}).toPath(),javaArray('java.nio.file.attribute.FileAttribute',0));
        end
    end
    bin=fullfile(folder,'matlab','bin');
    addpath(bin,'-begin');
    assert(strcmp(which('libis_setup'),fullfile(bin,'libis_setup.m')),'libis:shadow','Unexpected setup.');
    if ispc
        % A desktop launch need not inherit a compiler's DLL search path.
        % Use the verified provider directories only during the initial load.
        prior=getenv('PATH');
        resetPath=onCleanup(@()setenv('PATH',prior));
        locations=unique(cellfun(@fileparts,pin.providers,'UniformOutput',false),'stable');
        assert(~any(contains(locations,pathsep)),'libis:providers','Invalid provider directory.');
        setenv('PATH',[strjoin(locations,pathsep) pathsep prior]);
    end
    evalc('[file,deps]=libis_setup(pin.target,pin.api);');
    if ispc,clear resetPath;end
    assert(strcmp(file,fullfile(dest,['multi_mex.' mexext])) && ...
        strcmp(digest(deps.gmp),record.hashes{1}) && strcmp(digest(deps.mpfr),record.hashes{2}) && ...
        strcmp(deps.gmp_version,record.GMP) && strcmp(deps.mpfr_version,record.MPFR), ...
        'libis:providers','Loaded libraries differ from the approved build.');
    result=struct('folder',folder,'file',file,'pin',pin,'root',root);
    result.leased=exist('lease','var')~=0;
    if result.leased,setappdata(0,'libisProfileLease',lease);end
    setappdata(0,key,result);
catch err
    if isappdata(0,key),rmappdata(0,key);end
    clear multi_mex
    if isappdata(0,'libisActiveGateway'),rmappdata(0,'libisActiveGateway');end
    if isappdata(0,'libisProfileLease'),rmappdata(0,'libisProfileLease');end
    path(previous);
    discard(folder);
    rethrow(err)
end
label=pin.generation;
if flat
    label=pin.work;
    if isempty(label) && isfield(pin,'versionName'),label=pin.versionName;end
    if isempty(label),label=versionDir();end
end
fprintf('libis %s / %s / %s / %s\n',label,mexext,pin.target,pin.api);
end

function pin=publishBuild(src,root,generation,target,api)
assert((validWork(generation) || ~isempty(regexp(generation,'^[A-Za-z0-9][A-Za-z0-9_-]{0,47}$','once'))) && ...
    ~isempty(regexp(target,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')) && ~strcmp(target,'local') && ...
    ismember(string(api),["R2018a","R2017b"]),'libis:target','Invalid generation, target or API.');
assert(strcmp(which('libis_doctor'),fullfile(src,'matlab','bin','libis_doctor.m')), ...
    'libis:shadow','Activate a build from this source tree first.');
deps=libis_doctor();
gateway=which('multi_mex');
identity=libis_identity(gateway);
build=fileparts(gateway);
rel=fullfile('matlab','bin',['R' version('-release')],mexext,target,api);
local=fullfile(src,'build',['mex-R' version('-release') '-' mexext '-' api]);
if strcmp(build,local)
    evidence=jsondecode(fileread(fullfile(build,'libis-local-build.json')));
    assert(strcmp(evidence.gateway,identity.gateway) && strcmp(evidence.api,api) && ...
        strcmp(evidence.version,version),'libis:identity','Local build mismatch.');
    compiler=evidence.compiler;
else
    assert(strcmp(build,fullfile(src,rel)),'libis:target','Active gateway does not match selection.');
    evidence=jsondecode(fileread(fullfile(build,'acceptance.json')));
    assert(strcmp(evidence.gateway,identity.gateway) && strcmp(evidence.api,api) && ...
        strcmp(evidence.matlabVersion,version),'libis:identity','Missing acceptance evidence.');
    compiler=evidence.compiler;
end
list='matlab/runtime.sha256';
names=regexp(fileread(fullfile(src,list)),'(?m)^[0-9a-f]{64}  ([\w@./-]+)\r?$','tokens');
names=[{list},cellfun(@(v)v{1},names,'UniformOutput',false)];
common=inventory(src,names);
common.generation=generation;
common.inputs=inputHash(src);
base=fullfile(root,'versions',generation);
checkPath(root,base);
pin=struct('generation',generation,'relative',rel,'target',target,'api',api, ...
    'release',['R' version('-release')],'extension',mexext,'arch',computer('arch'));
pin.common=putSet(src,base,common,'common.json','COMMON_READY');
pin.providers={canonical(deps.gmp),canonical(deps.mpfr)};
record=inventory(build,{['multi_mex.' mexext],'libis-build.json'});
record.common=pin.common;
record.release=pin.release;
record.extension=mexext;
record.version=version;
record.arch=pin.arch;
record.api=api;
record.target=target;
record.compiler=compiler;
record.links=isfield(identity,'providers');
record.GMP=deps.gmp_version;
record.MPFR=deps.mpfr_version;
record.hashes=cellfun(@digest,pin.providers,'UniformOutput',false);
location=fullfile(base,rel);
checkPath(root,location);
pin.record=putSet(build,location,record,'environment.json','READY');
end

function value=inputHash(src)
% Hash normalized build inputs independently of the host or checkout path.
names={'CMakeLists.txt','matlab/multi_mex.c'};
for glob={'src/**/*.c','src/**/*.h','include/**/*.h','matlab/c/*.c','matlab/c/*.h','cmake/**/*.cmake'}
    files=dir(fullfile(src,glob{1}));
    files=files(~startsWith({files.name},'.#'));
    for k=1:numel(files)
        name=fullfile(files(k).folder,files(k).name);
        names{end+1}=strrep(name(numel(src)+2:end),filesep,'/'); %#ok<AGROW>
    end
end
rows=sort(names);
for k=1:numel(rows)
    raw=read(fullfile(src,rows{k}));
    raw(find(raw(1:end-1)==13 & raw(2:end)==10))=[];
    rows{k}=[rows{k} ' ' sha(raw)];
end
value=sha(uint8(strjoin(rows,newline)));
end

function pin=selectBuild(pins,target,api)
valid=strcmp({pins.release},['R' version('-release')]) & strcmp({pins.extension},mexext) & ...
    strcmp({pins.arch},computer('arch'));
if ~isempty(target),valid=valid & strcmp({pins.target},target);end
if isempty(api)
    api='R2018a';
    if isempty(target) && ~any(valid & strcmp({pins.api},api)),api='R2017b';end
end
pin=pins(valid & strcmp({pins.api},api));
assert(isscalar(pin),'libis:target','Specify one approved generation, target and API.');
assert(strcmp(pin.relative,fullfile('matlab','bin',pin.release,mexext,pin.target,pin.api)), ...
    'libis:target','Invalid approval.');
end

function info=inventory(folder,names)
info.names=names;
info.digests=cell(size(names));
info.sizes=zeros(size(names));
for k=1:numel(names)
    raw=read(fullfile(folder,names{k}));
    info.digests{k}=sha(raw);
    info.sizes(k)=numel(raw);
end
end

function hash=putSet(src,dst,info,name,marker)
data=unicode2native(jsonencode(info),'UTF-8');
hash=sha(data);
if ~isfolder(dst)
    [ok,msg,id]=mkdir(dst);
    assert(ok && isempty(id),'libis:conflict','Cannot reserve destination: %s',msg);
    transfer(src,dst,info);
    writeNew(fullfile(dst,name),data);
    writeNew(fullfile(dst,marker),uint8(hash));
end
verifySet(dst,name,marker,hash);
end

function info=verifySet(folder,name,marker,hash,flat)
if nargin<5,flat=false;end
file=fullfile(folder,name);
checkPath(folder,file);
checkPath(folder,fullfile(folder,marker));
assert(isfile(fullfile(folder,marker)) && isfile(file),'libis:pending','Incomplete sync: %s',folder);
assert(strcmp(fileread(fullfile(folder,marker)),hash),'libis:conflict','Different generation or build in %s',folder);
data=read(file);
assert(strcmp(sha(data),hash),'libis:conflict','Changed manifest: %s',file);
info=jsondecode(native2unicode(data','UTF-8'));
for k=1:numel(info.names)
    key=info.names{k};
    if flat,key=flatName(key);end
    item=fullfile(folder,key);
    checkPath(folder,item);
    verifyItem(item,info,k);
end
if flat,return;end % checkRelease enforces the complete flattened inventory.
paths=string(info.names);
paths=replace(paths,"/",filesep);
for dirName=reshape(unique(fileparts(paths)),1,[])
    files=dir(fullfile(folder,dirName));
    files=files(~[files.isdir]);
    ignore=[".DS_Store",".MATLABDriveTag"];
    if dirName=="",ignore=[ignore,string(name),string(marker)];end
    extra=setdiff(string({files.name}),ignore);
    if isempty(extra),continue;end
    extra=extra(~ismember(fullfile(dirName,extra),paths));
    assert(isempty(extra),'libis:conflict','Unexpected file in %s',fullfile(folder,dirName));
end
end

function transfer(src,dst,info,flat)
if nargin<4,flat=false;end
for k=1:numel(info.names)
    key=info.names{k};
    if flat,key=flatName(key);end
    file=fullfile(src,key);
    checkPath(src,file);
    data=verifyItem(file,info,k);
    out=fullfile(dst,info.names{k});
    if ~isfolder(fileparts(out)),mkdir(fileparts(out));end
    writeNew(out,data);
    verifyItem(out,info,k);
end
end

function raw=verifyItem(file,info,k)
raw=read(file);
assert(numel(raw)==info.sizes(k) && strcmp(sha(raw),info.digests{k}), ...
    'libis:conflict','File changed: %s',file);
end

function file=canonical(file)
if ispc
    file=char(System.IO.Path.GetFullPath(file));
else
    file=char(java.io.File(file).getCanonicalPath());
end
end

function checkPath(root,file)
if ispc
    assert(strcmp(canonical(file),file) && startsWith(file,[root filesep]),'libis:link','Outside shared tree.');
    while ~strcmp(root,file)
        if isfile(file) || isfolder(file)
            flags=System.IO.File.GetAttributes(file);
            assert(~flags.HasFlag(System.IO.FileAttributes.ReparsePoint),'libis:link','Unexpected link: %s',file);
        end
        file=fileparts(file);
    end
    return
end
p=java.io.File(file).toPath().toAbsolutePath();
base=java.io.File(root).toPath().toAbsolutePath();
assert(p.equals(p.normalize()) && p.startsWith(base),'libis:link','Outside shared tree.');
while ~p.equals(base)
    assert(~java.nio.file.Files.isSymbolicLink(p),'libis:link','Unexpected link: %s',file);
    p=p.getParent();
end
end

function writeNew(file,data)
if ispc
    stream=System.IO.File.Open(file,System.IO.FileMode.CreateNew,System.IO.FileAccess.Write);
    guard=onCleanup(@()stream.Dispose());
    stream.Write(data(:),int32(0),int32(numel(data)));
    return
end
assert(java.io.File(file).createNewFile(),'libis:conflict','Already exists: %s',file);
fid=fopen(file,'wb');
assert(fid>=0,'libis:shared','Cannot write %s',file);
guard=onCleanup(@()fclose(fid));
assert(fwrite(fid,data,'uint8')==numel(data),'libis:shared','Short write: %s',file);
end

function data=read(file)
fid=fopen(file,'rb');
assert(fid>=0,'libis:pending','Missing or unavailable: %s',file);
guard=onCleanup(@()fclose(fid));
entry=dir(file);
assert(isscalar(entry) && ~entry.isdir,'libis:pending','Missing file: %s',file);
data=fread(fid,entry.bytes,'*uint8');
assert(numel(data)==entry.bytes && ~isempty(data),'libis:pending','Incomplete file: %s',file);
end

function hash=digest(file)
hash=sha(read(file));
end

function value=sha(data)
if ispc
    md=System.Security.Cryptography.SHA256.Create();
    guard=onCleanup(@()md.Dispose());
    value=lower(reshape(dec2hex(uint8(md.ComputeHash(data(:))),2).',1,[]));
    return
end
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(data(:),'int8'));
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function discard(folder)
% Remove only the disposable direct child of the local temp directory.
if isfolder(folder) && strcmp(fileparts(canonical(folder)),canonical(fileparts(tempname)))
    if ispc
        % Windows may briefly retain the mapped MEX after clear multi_mex.
        attempts=61; % Up to 12 seconds of delay, only on contention.
        for attempt=1:attempts
            try
                if isfolder(folder),System.IO.Directory.Delete(folder,true);end
                return
            catch err
                if attempt==attempts
                    warning('libis:cleanup','Close MATLAB and remove %s: %s',folder,err.message);
                    return
                end
                pause(0.2)
            end
        end
    end
    [ok,msg]=rmdir(folder,'s');
    if ~ok,warning('libis:cleanup','%s',msg);end
end
end

function cleanup=profileLease(local,exclusive)
file=fullfile(local,'.libis-lock');
checkPath(local,file)
try
    if ispc
        share=System.IO.FileShare.Read;
        if exclusive,share=System.IO.FileShare.None;end
        stream=System.IO.File.Open(file,System.IO.FileMode.Open,System.IO.FileAccess.Read,share);
        cleanup=onCleanup(@()stream.Dispose());
    else
        access='r';if exclusive,access='rw';end
        stream=java.io.RandomAccessFile(file,access);
        cleanup=onCleanup(@()stream.close());
        channel=stream.getChannel();
        lock=channel.tryLock(int64(0),intmax('int64'),~exclusive);
        assert(~isempty(lock),'libis:busy','Profile in use.');
    end
catch
    error('libis:busy','Profile busy or inaccessible. Close active sessions first.');
end
end

function name=flatName(name)
name=strrep(name,filesep,'/');
if startsWith(name,'matlab/'),name=name(8:end);end
end

function list=checkRelease(base,expected)
for name={'READY','release.json'}
    checkPath(base,fullfile(base,name{1}));
end
assert(isfile(fullfile(base,'READY')) && strcmp(fileread(fullfile(base,'READY')),expected), ...
    'libis:pending','Release missing or not approved.');
bytes=read(fullfile(base,'release.json'));
assert(strcmp(sha(bytes),expected),'libis:conflict','Release manifest changed.');
list=jsondecode(native2unicode(bytes','UTF-8'));
names=flatInventory(base,'');
assert(list.format==2 && isequal(names(:),list.names(:)) && ...
    numel(unique(lower(string(names))))==numel(names),'libis:conflict','Unexpected release inventory.');
for k=1:numel(names)
    verifyItem(fullfile(base,names{k}),list,k);
end
end

function ok=validWork(name)
% New drafts must also be selectable by the standalone numbered launcher.
part='(0|[1-9][0-9]*)';
ok=ischar(name) && isrow(name) && numel(name)<=48 && ...
    ~isempty(regexp(name,['^' part '[.]' part '[.]' part '-dev[.][1-9][0-9]*$'],'once'));
end

function name=versionDir()
% LIBIS release number. Keep independent of the MATLAB release and build ID.
name='1.1.0';
end

function names=flatInventory(root,rel)
names={};
entries=dir(fullfile(root,rel));
for i=1:numel(entries)
    n=entries(i).name;
    if ismember(n,{'.','..','.DS_Store','.MATLABDriveTag'}),continue;end
    key=strrep(fullfile(rel,n),filesep,'/');
    checkPath(root,fullfile(root,rel,n));
    if isempty(rel) && ismember(n,{'READY','release.json','draft.json'}),continue;end
    if entries(i).isdir
        names=[names flatInventory(root,key)]; %#ok<AGROW>
    else
        names{end+1}=key; %#ok<AGROW>
    end
end
names=sort(names);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

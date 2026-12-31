function varargout=libis(varargin)
%LIBIS Start, inspect or stop libis in this MATLAB session.
%   libis('start') is silent on success. libis('start','verbose') prints status and paths.
%   起動成功時は通常無表示です。libis('start','verbose') で状態とパスを表示します。
%   From source, libis('select',folder) changes only libis.json after verification.
%   libis('purge',destination) deletes one unselected recorded runtime on confirmation.
%   Omit the path to choose it. Append 'check' for a read-only preview.
%   All select operations skip loading unless 'check' is given. Enter cancels confirmation.
%   通常の select は静的検査だけで切り替えます。実ロードの確認には 'check' を使います。
%   ソース直下で select は既存の導入先に切替、purge は未選択の1コピーを確認後に削除。
%   パス省略で選択、末尾に 'check' を付けると事前検査のみ。
%   From a copied runtime, run libis('start'), libis('status') or libis('stop').
%   libis('start') selects the newest compatible approved or local version.
%   libis('start','Profile',file,'Work',name,'Target',target,'API',api)
%   selects a trusted profile explicitly. Work, Target and API are optional.
%   libis('start',absolutePath,true) loads a local build, false a package.
%   libis('start','1.1.0-dev.2') selects an approved development version.
%   s=libis('status') returns the current state without starting MATLAB or a MEX.
%   candidateVerified requires a matching numbered path or approved shared pin.
%   同じ版番号でも別の導入先は一致と判定しません。
%   s.selectedPath is the configured root. s.activePath is the loaded runtime root.
%   選択先は selectedPath、起動中の実体は activePath。未設定時は空文字です。
%   setup writes libis.m and libis.json to userpath. Put libis('start')
%   in your own code or optionally in startup.m. Setup never edits startup.m.
%   libis('stop') silently detaches the runtime. Save and clear multi values first.
%   libis('stop','verbose') reports the resulting state and selection.
%   解除時は通常無表示です。libis('stop','verbose') で解除後の状態と選択先を表示します。
%   Start and stop also accept one output. Neither changes the default profile.
%   From the source root, libis('start',absolutePath) selects a local build.
%   Start keeps the launcher on the path across folder changes until stop.
%   起動後は解除までフォルダー移動後も libis を呼び出せます。
%   libis('status','fresh') or libis('status','auto') checks a fresh session.
%   libis('help','full') lists options. Use libis('help','ja','full') for Japanese.
%   日本語の簡易表示は libis('help','ja')、詳細は libis('help','ja','full')。
nargoutchk(0,1);
quick=nargin==1 && ~nargout && ischar(varargin{1}) && strcmp(varargin{1},'start');
if quick
    action='start';
else
    if nargin==0
        nargoutchk(0,0);
        show_help();
        return
    end
    action=as_text(varargin{1});
    quick=nargin==1 && ~nargout && strcmp(action,'start');
    if strcmp(action,'help')
        nargoutchk(0,0);
        show_help(varargin{2:end});
        return
    end
end
% Normalize only session syntax; keep the common one-argument call cheap.
verbose=nargin==2 && any(strcmp(action,{'start','stop'})) && strcmp(as_text(varargin{2}),'verbose');
if (quick || (verbose && ~nargout && strcmp(action,'start'))) && ...
        strcmp(getenv('LIBIS_SKIP_STARTUP'),'1') && ~isempty(getenv('LIBIS_WORKER'))
    return
end
name='';
destination=nargin==3 && strcmp(action,'start') && any(strcmp(as_text(varargin{2}),{'dest','--dest'}));
if destination
    name=as_text(varargin{3});
    assert(absolute_path(name),'Expected one absolute destination.');
elseif nargin==2 && ~verbose && strcmp(action,'start')
    name=as_text(varargin{2});
end
selection=[];configFile='';raw='';
if quick || verbose || (nargin==1 && any(strcmp(action,{'start','stop','status'}))) || ...
        (~isempty(name) && ~absolute_path(name))
    [selection,configFile,raw,reused]=selected_copy(action,quick);
    if reused,return;end
end
here=fileparts(mfilename('fullpath'));
source=isfile(fullfile(here,'setup','libis_activate.m'));
if strcmp(action,'start') || strcmp(action,'stop') || (strcmp(action,'status') && nargin==1)
    if ~verbose && ~strcmp(action,'start')
        narginchk(1,1);
    end
    if isempty(selection) && strcmp(action,'stop') && isappdata(0,'libisActiveGateway')
        entry=[];problem='';
    elseif isempty(selection)
        [entry,problem]=registration(here,source);
    else
        entry=selection;problem='';
    end
    % Active calls that report status need current candidates only once.
    reportStart=strcmp(action,'start') && ~quick;
    if strcmp(action,'status') || (reportStart && isappdata(0,'libisActiveGateway'))
        s=session_status(entry,problem);
    else
        s=session_status([],problem);
    end
    if strcmp(action,'start')
        assert(isempty(problem),'libis:shadow','%s',problem)
        assert(~strcmp(s.state,'cleanupPending'),'libis:cleanup','Restart MATLAB before activation.');
        assert(~strcmp(s.state,'conflict'),'libis:shadow','%s',s.reason)
        if strcmp(s.state,'active')
            if ~isempty(selection)
                active=getappdata(0,'libisActiveGateway');
                assert(isfield(active,'selection') && isequal(active.selection,selection), ...
                    'libis:busy','Selection changed. Save and clear multi values and call libis(''stop'') first.');
                if quick
                    if isfield(active,'configFile')
                        active.configFolder=fileparts(configFile);active.configFile=configFile;active.configText=raw;
                        setappdata(0,'libisActiveGateway',active);
                    end
                    return
                end
            end
            assert((nargin<3 || destination) && (isempty(name) || strcmp(name,s.version) || ...
                (absolute_path(name) && startsWith(s.gateway,[name filesep]))),'libis:busy','Stop before switching.');
        else
            if nargin>=3 && ~destination
                explicit_start(entry,here,varargin(2:end));
            elseif ~isempty(name) && absolute_path(name)
                require_source(source);
                quiet_activation(@() activate_local(name));
            elseif isempty(entry) && isempty(name)
                require_source(source);
                quiet_activation(@() activate_local(''));
            else
                try
                    start_registered(entry,name,configFile,raw);
                catch err
                    if isstruct(entry)
                        fprintf(2,['Cannot start from %s. Check the selection with check or ' ...
                            'select the previous folder from the source root.\n'],entry.root);
                    end
                    rethrow(err)
                end
            end
            % A copied or shared launcher may only be visible through pwd.
            if ~source || ~isempty(entry) || (nargin>=3 && ~destination)
                a=getappdata(0,'libisActiveGateway');
                if ~any(strcmp(strsplit(path,pathsep),here))
                    addpath(here,'-begin');
                    a.launcher=here;
                    a.folders{end+1}=here;
                    setappdata(0,'libisActiveGateway',a);
                end
            end
            if ~nargout && ~verbose,return;end
            s=session_status(entry,problem);
        end
    elseif strcmp(action,'stop')
        stop_session(s);
        if ~nargout && ~verbose,return;end
        s=session_status(entry,problem);
    end
    if verbose || (~nargout && strcmp(action,'status')),print_summary(s);end
    if nargout,varargout{1}=s;end
    return
end
nargoutchk(0,0);
if any(strcmp(action,{'enable','disable'}))
    error('libis:startup','Add or remove libis(''start'') in your own startup.m.');
end
require_source(source);
[profile,options,inspect,manage]=parse_arguments(action,varargin{2:end});
run_command(profile,action,options,inspect,manage);
if strcmp(action,'build') && ~inspect
    activate_local('');
end
end

function [cfg,file,raw,reused]=selected_copy(action,quick)
cfg=[];file='';raw='';reused=false;
folder=userpath;
% Only a registered local selection can bypass the existence probe.
a=getappdata(0,'libisActiveGateway');
same=strcmp(action,'start') && isfield(a,'configFolder') && strcmp(folder,a.configFolder);
if same
    file=a.configFile;
elseif ~isempty(folder)
    file=fullfile(folder,'libis.json');
end
if isempty(file) || (~same && ~isfile(file))
    if strcmp(action,'start') && ((~isempty(folder) && isfile(fullfile(folder,'libis.m'))) || ...
            isfield(a,'selection'))
        error('libis:profile','Missing libis.json. Run setup from the source root.');
    end
    return
end
try
    raw=fileread(file);
catch
    if strcmp(action,'stop'),return;end
    error('libis:profile','Cannot read libis.json. Check permissions and synchronization.');
end
if same && strcmp(raw,a.configText)
    cfg=a.selection;
    reused=quick && ~isappdata(0,'libisCleanupPending') && ~isappdata(0,'libisProfileLease') && ...
        ~isappdata(0,'libisSharedRuntime') && strcmp(which('multi_mex'),a.file) && ...
        isfile(a.file) && strcmp(which('multi'),a.classFile) && ...
        strcmp(which('libis_unsetup'),a.unsetupFile);
    return
end
try
    cfg=jsondecode(raw);
    assert(isscalar(cfg) && isstruct(cfg) && ischar(cfg.root) && isrow(cfg.root) && absolute_path(cfg.root));
    assert(~contains(cfg.root,pathsep));
    if ~isfield(cfg,'dll'),cfg.dll='';end
    if ~isfield(cfg,'fixed'),cfg.fixed=false;end
    assert(islogical(cfg.fixed) && isscalar(cfg.fixed) && ischar(cfg.dll) && ...
        (isempty(cfg.dll) || (isrow(cfg.dll) && absolute_path(cfg.dll) && ~contains(cfg.dll,pathsep))));
catch
    if strcmp(action,'stop'),cfg=[];warning('libis:profile','Invalid libis.json. Stopping the active copy.');return;end
    error('libis:profile','Invalid libis.json. Run setup from the source root.');
end
end

function tf=absolute_path(name)
% Windows MATLAB can run without a JVM.
if ispc
    tf=~isempty(regexp(name,'^([A-Za-z]:[\\/]|\\\\[^\\/]+[\\/][^\\/]+)','once'));
else
    tf=startsWith(name,'/');
end
end

function require_source(source)
assert(source,'libis:source','Run this operation from the libis source root.');
end

function [entry,problem]=registration(here,source)
% Only consider explicitly visible launchers. Never scan a drive for profiles.
entry='';problem='';
paths=which('libis','-all');
if ischar(paths),paths=cellstr(paths);end
for i=1:numel(paths)
    folder=fileparts(paths{i});
    if source && strcmp(folder,here),continue;end
    if ~source && ~strcmp(folder,here) && copied_runtime(here) && isfile(fullfile(folder,'local.json'))
        % The startup launcher for this same numbered installation is equivalent.
        c=jsondecode(fileread(fullfile(folder,'local.json')));
        if strcmp(c.parent,fileparts(here)),continue;end
    end
    if ~isempty(entry) && ~strcmp(entry,folder)
        problem='Multiple launchers. Check which libis -all.';return
    end
    entry=folder;
end
if ~source,entry=here;end
if isempty(entry),return;end
if isfile(fullfile(entry,'local.json')) || copied_runtime(entry),return;end
for n={'libis_shared'}
    file=fullfile(entry,[n{1} '.m']);
    if ~isfile(file) || ~strcmp(which(n{1}),file)
        problem='Incomplete or shadowed launcher. Check which libis -all and which libis_shared -all.';return
    end
end
end

function tf=copied_runtime(folder)
tf=isfile(fullfile(folder,'matlab','runtime.sha256')) && ...
    isfile(fullfile(folder,'matlab','bin','libis_setup.m')) && ...
    ~isfile(fullfile(folder,'setup','libis_activate.m'));
end

function tf=numbered(name)
part='(0|[1-9][0-9]*)';
tf=numel(name)<=48 && ~isempty(regexp(name,['^' part '[.]' part '[.]' part '(-dev[.][1-9][0-9]*)?$'],'once'));
end

function [names,files,root,local,dll,def]=candidates(entry)
% Only enumerate approved profiles or the registered local parent.
names={};files={};root='';dll='';def='';
if isstruct(entry)
    root=entry.root;local=true;dll=entry.dll;
    assert(isfolder(root),'libis:profile','Selected tree is missing. Run setup again.');
    if entry.fixed,names={''};files={root};return;end
else
    config=fullfile(entry,'local.json');
    local=isfile(config);
    if local
        c=jsondecode(fileread(config));
        root=c.parent;dll=c.dll;
        assert(absolute_path(root) && (isempty(dll) || absolute_path(dll)),'libis:profile','Invalid local registration.');
    elseif copied_runtime(entry)
        local=true;
        [root,stem,ext]=fileparts(entry);
        if ~numbered([stem ext])
            names={''};files={entry};return
        end
    end
end
if local
    items=dir(root);
    for item=reshape(items,1,[])
        if item.isdir && numbered(item.name)
            names{end+1}=item.name;files{end+1}=fullfile(root,item.name);
        end
    end
else
    suffix=['-R' version('-release') '-' mexext '.mat'];
    f=default_file(entry);
    if ~isfile(f),return;end
    c=load(f,'-mat','location','approved');
    root=c.location;
    def=libis_shared('versionDir');
    if isfield(c.approved,'versionName'),def=c.approved(1).versionName;end
    assert(numbered(def) && ~contains(def,'-dev.'),'libis:profile','Invalid release profile.');
    names={def};files={f};
    for prefix={'work-','release-'}
        items=dir(fullfile(entry,[prefix{1} '*' suffix]));
        for item=reshape(items,1,[])
            n=item.name(numel(prefix{1})+1:end-numel(suffix));
            if ~item.isdir && numbered(n) && contains(n,'-dev.')==strcmp(prefix{1},'work-')
                assert(~any(strcmp(names,n)),'libis:conflict','Ambiguous version registration.');
                names{end+1}=n;files{end+1}=fullfile(entry,item.name);
            end
        end
    end
end
keys=cell(size(names));
for k=1:numel(names)
    parts=strsplit(strrep(names{k},'-dev.','.'),'.');
    key='';
    for j=1:3,key=[key sprintf('%048s',parts{j})];end
    if numel(parts)==4,key=[key '0' sprintf('%048s',parts{4})];else,key=[key '1'];end
    keys{k}=key;
end
[~,order]=sort(keys);order=flip(order);names=names(order);files=files(order);
end

function start_registered(entry,name,configFile,raw)
assert(isempty(name) || numbered(name),'libis:version','Invalid version.');
assert(~isempty(entry),'libis:profile','Add the registered launcher folder.');
[names,files,root,local,dll,def]=candidates(entry);
if ~isempty(name)
    i=find(strcmp(names,name));
    assert(isscalar(i),'libis:profile','Version not registered.');
    names=names(i);files=files(i);
end
reason={};
for i=1:numel(names)
    n=names{i};before=path;
    try
        if local
            folder=files{i};
            if ispc
                assert(~System.IO.File.GetAttributes(folder).HasFlag(System.IO.FileAttributes.ReparsePoint),'libis:link','Linked version folder.');
            else
                assert(~java.nio.file.Files.isSymbolicLink(java.io.File(folder).toPath()),'libis:link','Linked version folder.');
            end
            prefix=['mex-R' version('-release') '-' mexext '-'];
            api='R2018a';
            if (isstruct(entry) || copied_runtime(entry)) && ~isfolder(fullfile(folder,'build',[prefix api]))
                api='R2017b';
            end
            assert(isfolder(folder) && (isstruct(entry) || isfile(fullfile(folder,'matlab','runtime.sha256'))) && ...
                isfile(fullfile(folder,'build',[prefix api],'libis-build.json')), ...
                'libis:missing','Incomplete runtime.');
            if isstruct(entry)
                assert(copied_runtime(folder) && isfile(fullfile(folder,'libis.m')) && ...
                    ~isfile(fullfile(folder,'READY')) && ~isfile(fullfile(folder,'release.json')), ...
                    'libis:profile','Incomplete or nonlocal tree. Check synchronization or rerun setup.');
            end
            local_start(folder,true,dll,api,entry,configFile,raw);
        else
            file=files{i};libis_shared('guard',entry,file);
            cfg=load(file,'-mat','approved','location');
            pins=cfg.approved;
            assert(strcmp(cfg.location,root) && ~isempty(pins) && all([pins.format]==2), ...
                'libis:profile','Inconsistent approval.');
            work='';
            if contains(n,'-dev.'),work=n;
            elseif ~strcmp(n,def) || isfield(pins,'versionName')
                assert(isfield(pins,'versionName') && all(strcmp({pins.versionName},n)),'libis:profile','Wrong release.');
            end
            assert(all(strcmp({pins.work},work)),'libis:profile','Wrong work profile.');
            valid=strcmp({pins.release},['R' version('-release')]) & strcmp({pins.extension},mexext) & strcmp({pins.arch},computer('arch'));
            if any(valid & strcmp({pins.api},'R2018a')),valid=valid & strcmp({pins.api},'R2018a');end
            assert(nnz(valid)<=1,'libis:approval','Ambiguous approved builds.');
            quiet_activation(@() libis_shared('start',root,pins,'','',file));
        end
        if ~isempty(reason),warning('libis:fallback','Skipped %s',strjoin(reason,'; '));end
        return
    catch err
        path(before)
        if ~isempty(name) || any(strcmp(err.identifier,{'libis:shadow','libis:profile','libis:approval','libis:link','libis:busy','libis:cleanup'})) || ...
                isappdata(0,'libisActiveGateway') || isappdata(0,'libisCleanupPending') || isappdata(0,'libisProfileLease')
            rethrow(err)
        end
        reason{end+1}=[n ' ' err.message];
    end
end
error('libis:unavailable','No usable libis version. %s',strjoin(reason,'; '));
end

function quiet_activation(activate)
% Capture routine diagnostics only on first activation. If a warning is
% emitted, preserve the whole transcript, including multiple warnings.
[previous,id]=lastwarn;
lastwarn('','');
try
    transcript=evalc('activate();');
catch err
    if isempty(lastwarn),lastwarn(previous,id);end
    rethrow(err)
end
if isempty(lastwarn)
    lastwarn(previous,id);
else
    fprintf('%s',transcript);
end
end

function setup_local(api)
% Two outputs request the full provider checks even in silent mode.
[~,~]=libis_setup('local',api);
end

function local_start(root,local,dll,api,entry,configFile,raw)
if nargin<4,api='R2018a';end
before=path;
base=fullfile(root,'matlab','bin');
try
    if ~isempty(dll)
        env=getenv('PATH');reset=onCleanup(@()setenv('PATH',env));
        setenv('PATH',[dll pathsep env]);
    end
    addpath(base,'-begin');
    assert(strcmp(which('libis_setup'),fullfile(base,'libis_setup.m')),'libis:shadow','Unexpected setup.');
    if local
        quiet_activation(@() setup_local(api));
    else
        quiet_activation(@() libis_setup());
    end
    a=getappdata(0,'libisActiveGateway');a.priorPath=before;
    if nargin>=5 && isstruct(entry)
        a.selection=entry;a.configFolder=fileparts(configFile);a.configFile=configFile;a.configText=raw;
        a.classFile=fullfile(root,'matlab','@multi','multi.m');
        a.unsetupFile=fullfile(base,'libis_unsetup.m');
    end
    setappdata(0,'libisActiveGateway',a);
catch err
    path(before);rethrow(err)
end
end

function explicit_start(entry,here,args)
if numel(args)==2 && (islogical(args{2}) || isnumeric(args{2}))
    assert(absolute_path(args{1}) && isscalar(args{2}) && ismember(args{2},[0 1]),'libis:args','Invalid path or mode.');
    local_start(char(args{1}),logical(args{2}),'');return
end
p=inputParser;p.PartialMatching=false;
for key={'Profile','Work','Target','API'},addParameter(p,key{1},'');end
assert(mod(numel(args),2)==0 && numel(unique(lower(string(args(1:2:end)))))==numel(args)/2,'libis:args','Duplicate or missing option.');
parse(p,args{:});o=p.Results;
work=char(o.Work);file=char(o.Profile);
if ~isempty(work),assert(numbered(work) && contains(work,'-dev.'),'libis:work','Invalid draft.');end
if isempty(entry)
    entry=fullfile(here,'setup');before=path;addpath(entry,'-begin');
    cleanup=onCleanup(@()restore_helper(entry,before));
end
assert(strcmp(which('libis_shared'),fullfile(entry,'libis_shared.m')),'libis:shadow','Unexpected launcher.');
if isempty(file)
    file=default_file(entry);
    if ~isempty(work),file=fullfile(entry,['work-' work '-R' version('-release') '-' mexext '.mat']);end
end
assert(absolute_path(file) && isfile(file),'libis:profile','Specify a trusted absolute profile path.');
cfg=load(file,'-mat','location','approved');
if isfield(cfg.approved,'work')
    assert(all(strcmp({cfg.approved.work},work)),'libis:work','Wrong draft profile.');
else
    assert(isempty(work),'libis:work','Expected a draft profile.');
end
quiet_activation(@() libis_shared('start',cfg.location,cfg.approved,char(o.Target),char(o.API),file));
end

function restore_helper(entry,before)
if ~isappdata(0,'libisSharedRuntime') && ~any(strcmp(strsplit(before,pathsep),entry)),rmpath(entry);end
end

function file=default_file(entry)
file=fullfile(entry,['libis-R' version('-release') '-' mexext '.mat']);
end

function print_summary(s)
parts={s.state,s.source,s.version,s.target,s.api};
parts=unique(parts(~cellfun('isempty',parts) & ~strcmp(parts,'unknown')),'stable');
if ~isempty(s.defaultVersion),parts{end+1}=['(default ' s.defaultVersion ')'];end
fprintf('libis %s\n',strjoin(parts,' '));
if ~isempty(s.selectedPath)
    fprintf('Selected path: %s\n',s.selectedPath);
end
if ~isempty(s.activePath) && ~strcmp(s.activePath,s.selectedPath)
    fprintf('Active path:   %s\n',s.activePath);
end
if ~isempty(s.reason),fprintf('%s\n',s.reason);end
end

function s=session_status(entry,problem)
s=struct('state','inactive','source','unknown','version','','defaultVersion','',...
    'buildId','','releaseHash','','target','','api','','matlabRelease',['R' version('-release')],...
    'mexext',mexext,'gateway','','reason','','selectedPath','','activePath','');
s.nextVersion='';s.candidateVerified=false;
if ~isempty(problem),s.state='conflict';s.reason=problem;return;end
candidate='';local=false;
if ~isempty(entry)
    try
        if isstruct(entry),s.selectedPath=entry.root;end
        [names,files,root,local,~,s.defaultVersion]=candidates(entry);
        if ischar(entry) && copied_runtime(entry) && isequal(names,{''})
            root=entry;
        end
        s.selectedPath=root;
        if ~isempty(names),s.nextVersion=names{1};candidate=files{1};end
    catch err
        s.reason=err.message;
    end
end
if isappdata(0,'libisCleanupPending')
    s.state='cleanupPending';s.reason='Close MATLAB and check the temporary folder.';return
end
shared=isappdata(0,'libisSharedRuntime');
active=isappdata(0,'libisActiveGateway');
lease=isappdata(0,'libisProfileLease');
if ~shared && ~active && ~lease && isempty(which('multi_mex')),return;end
selectionProblem=s.reason;
s.state='conflict';s.reason='Inconsistent gateway or profile. Check which multi_mex -all.';
if ~active || (~shared && lease),return;end
a=getappdata(0,'libisActiveGateway');
if ~isstruct(a) || ~all(isfield(a,{'file','base','folders'})) || ...
        ~strcmp(which('multi_mex'),a.file) || ~isfile(a.file) || ...
        ~strcmp(which('multi'),fullfile(fileparts(a.base),'@multi','multi.m')) || ...
        ~strcmp(which('libis_unsetup'),fullfile(a.base,'libis_unsetup.m')),return;end
s.gateway=a.file;
if shared
    r=getappdata(0,'libisSharedRuntime');
    if ~isstruct(r) || ~all(isfield(r,{'file','pin','folder'})) || ~strcmp(a.file,r.file) || ...
            ~strcmp(a.base,fullfile(r.folder,'matlab','bin')),return;end
    if isfield(r,'leased') && r.leased~=lease,return;end
    if isempty(which('libis_shared')),return;end
    pin=r.pin;
    if ~isstruct(pin) || ~isscalar(pin) || ~all(isfield(pin,{'generation','target','api'})),return;end
    if isfield(pin,'format') && pin.format==2 && ~all(isfield(pin,{'work','releaseHash'})),return;end
    s.buildId=pin.generation;s.target=pin.target;s.api=pin.api;
    s.source='legacy';
    if isfield(pin,'format') && pin.format==2
        s.source='registered';s.releaseHash=pin.releaseHash;s.version=pin.work;
        if isempty(s.version)
            if isfield(pin,'versionName'),s.version=pin.versionName;else,s.version=libis_shared('versionDir');end
        end
    end
else
    s.source='package';
    if startsWith(a.file,[fullfile(fileparts(fileparts(a.base)),'build') filesep])
        s.source='local';s.target='local';
        [~,stem,ext]=fileparts(fileparts(fileparts(a.base)));
        if numbered([stem ext]),s.version=[stem ext];end
    else
        [~,s.target]=fileparts(fileparts(fileparts(a.file)));
    end
    s.api=regexp(a.file,'R201[78][ab]','match','once');
    if isempty(s.api),s.api='';end
end
s.activePath=fileparts(fileparts(a.base));
s.state='active';s.reason=selectionProblem;
if isempty(s.version) || ~strcmp(s.version,s.nextVersion) || ~isempty(selectionProblem),return;end
if local && ~shared
    % Equal version labels under different installation roots are unrelated.
    s.candidateVerified=strcmp(candidate,s.activePath);
elseif ~local && shared && isfield(r,'root') && strcmp(r.root,s.selectedPath)
    try
        profile=load(candidate,'-mat','location','approved');
        s.candidateVerified=strcmp(profile.location,r.root) && ...
            any(arrayfun(@(approved) isequal(approved,pin),profile.approved));
    catch err
        s.reason=err.message;
    end
end
end

function stop_session(s)
if strcmp(s.state,'inactive'),return;end
assert(strcmp(s.state,'active'),'libis:shadow','%s',s.reason)
assert(~mislocked('multi_mex'),'libis:busy','Unlock the active MEX or restart MATLAB.');
if isappdata(0,'libisSharedRuntime')
    libis_shared('stop');
else
    a=getappdata(0,'libisActiveGateway');
    libis_unsetup();
    if isfield(a,'priorPath')
        % Undo only our changes, keeping unrelated later additions and removals.
        before=strsplit(a.priorPath,pathsep);
        keep=before(ismember(before,[{a.base,fileparts(a.base)} a.folders]));
        if isempty(keep),return;end
        now=strsplit(path,pathsep);
        merged=now;
        for i=1:numel(keep)
            k=find(strcmp(before,keep{i}),1);
            j=find(ismember(before(k+1:end),merged),1);
            pos=numel(merged)+1;
            if ~isempty(j),pos=find(strcmp(merged,before{k+j}),1);end
            merged=[merged(1:pos-1) keep(i) merged(pos:end)]; %#ok<AGROW>
        end
        path(strjoin(merged,pathsep));
    end
end
end

function show_help(varargin)
if nargin==0
    args={};detail=false;
else
    args=cellfun(@as_text,varargin,'UniformOutput',false);
    assert(all(ismember(args,{'en','ja','full'})) && numel(unique(args))==numel(args) && ...
        ~all(ismember({'en','ja'},args)),'Use libis(''help'',[language],[''full'']).');
    detail=any(strcmp(args,'full'));
end
% BEGIN GENERATED HELP
if any(strcmp(args,'ja'))
    fprintf([ ...
        'libis(''action'', ...)    [ ] は省略可能\n' ...
        '\n' ...
        '現在の MATLAB セッション\n' ...
        '  start [version|path]  選択先、指定版または絶対パスで静かに起動\n' ...
        '  start verbose         起動済みの場合も状態とパスを表示\n' ...
        '  status                現在の状態を表示\n' ...
        '  stop                  このセッションで無表示で解除\n' ...
        '  stop verbose          解除後の状態と選択先を表示\n' ...
        '\n' ...
        'ソース直下で実行\n' ...
        '  setup                 インストールして選択\n' ...
        '  update                導入済みコピーを更新\n' ...
        '  build                 ビルドして有効化\n' ...
        '  copy | install        選択を変えずにコピー\n' ...
        '  select [folder]       次回起動用に既存コピーを選択\n' ...
        '  purge [folder]        未選択の実行用フォルダを１つ削除\n' ...
        '  uninstall             未変更の管理対象コピーを削除\n' ...
        '  status fresh          新規 MATLAB で検査\n' ...
        '\n' ...
        'setup は userpath の libis.m と libis.json を上書きします。\n' ...
        '任意で startup.m に libis(''start'') を追加できます。\n' ...
        'select / purge は check で検査のみ。確認時は Enter で取消。\n' ...
        '確定には操作名を入力。select の実ロード検査は check 時のみ。\n' ...
        '\n']);
    if detail
        fprintf([ ...
            'オプション\n' ...
            '  dest PATH             配置・更新・アンインストール先の絶対パス\n' ...
            '  dest PATH             select は親か固定先、purge は最終フォルダ\n' ...
            '  parent DIR            setup / copy / install の親（dest と排他）\n' ...
            '  overwrite             setup / copy / install の配布ファイルを上書き\n' ...
            '  release R2026b        MATLAB リリースを指定（既定は自動検出）\n' ...
            '  batch                 配置先の質問を省略。削除の承認は不可\n' ...
            '  check                 変更せずに検査\n' ...
            '  dry-run               引数のみ確認（check と排他）\n' ...
            '  verbose               診断情報を表示\n' ...
            '  start dest PATH       絶対パスでの起動と同じ\n' ...
            '  [profile] [release]   build / setup / update でオプションの前に指定\n' ...
            '  console | gui         フォルダ選択に端末または画面を使用\n' ...
            '  status profile        status fresh と同じ新規検査\n' ...
            '\n']);
    end
    fprintf([ ...
        '使用例\n' ...
        '  libis(''start'',''verbose'')\n' ...
        '    起動して選択先と使用中のパスを表示します。\n' ...
        '  libis(''setup'',''macos-brew'',''parent'',userpath,''check'')\n' ...
        '    Homebrew 環境で userpath 配下への導入可否だけを確認します。\n' ...
        '  libis(''setup'',''macos-brew'',''parent'',userpath,''overwrite'',''batch'')\n' ...
        '    質問なしで導入し、配布ファイルを上書きして選択します。\n' ...
        '  libis(''copy'',''parent'',tempdir,''overwrite'',''dry-run'')\n' ...
        '    一時フォルダーへのコピー引数を表示します。書き込みはしません。\n' ...
        '  libis(''build'',''release'',''R2026b'',''check'',''verbose'')\n' ...
        '    R2026b のビルド環境を診断します。ビルドは行いません。\n' ...
        '  libis(''status'',''fresh'',''verbose'')\n' ...
        '    新規 MATLAB セッションの状態を診断情報付きで確認します。\n' ...
        '  libis(''help'',''ja'',''full'')\n' ...
        '    全オプションを日本語で表示します。\n']);
else
    fprintf([ ...
        'libis(''action'', ...)    Brackets indicate optional arguments.\n' ...
        '\n' ...
        'Current MATLAB session\n' ...
        '  start [version|path]  Start silently by selection, version or absolute path\n' ...
        '  start verbose         Show status and paths, even if already active\n' ...
        '  status                Show the current session\n' ...
        '  stop                  Deactivate silently in this session\n' ...
        '  stop verbose          Show status and selection after stopping\n' ...
        '\n' ...
        'From the source root\n' ...
        '  setup                 Install and select a copy\n' ...
        '  update                Update an existing copy\n' ...
        '  build                 Build and activate\n' ...
        '  copy | install        Copy without changing the selection\n' ...
        '  select [folder]       Select an existing copy for the next start\n' ...
        '  purge [folder]        Delete one unselected runtime directory\n' ...
        '  uninstall             Remove an unchanged managed copy\n' ...
        '  status fresh          Check a fresh MATLAB session\n' ...
        '\n' ...
        'Setup replaces libis.m and libis.json in userpath.\n' ...
        'Optional startup.m line: libis(''start'')\n' ...
        'select / purge: check previews only. Enter cancels confirmation.\n' ...
        'Type the action to confirm. For select, add check to test loading.\n' ...
        '\n']);
    if detail
        fprintf([ ...
            'Options\n' ...
            '  dest PATH             Absolute target for placement, update or uninstall\n' ...
            '  dest PATH             select: parent or fixed copy / purge: final copy\n' ...
            '  parent DIR            setup / copy / install: parent instead of dest\n' ...
            '  overwrite             setup / copy / install: replace supplied files\n' ...
            '  release R2026b        Pin MATLAB release (default: auto detection)\n' ...
            '  batch                 Skip placement prompt, never confirm deletion\n' ...
            '  check                 Inspect without applying changes\n' ...
            '  dry-run               Show arguments only (exclusive with check)\n' ...
            '  verbose               Show diagnostic messages\n' ...
            '  start dest PATH       Same as start with an absolute path\n' ...
            '  [profile] [release]   build / setup / update: before options\n' ...
            '  console | gui         Choose a text or desktop folder prompt\n' ...
            '  status profile        Same fresh check as status fresh\n' ...
            '\n']);
    end
    fprintf([ ...
        'Examples\n' ...
        '  libis(''start'',''verbose'')\n' ...
        '    Start and show the selected and active paths.\n' ...
        '  libis(''setup'',''macos-brew'',''parent'',userpath,''check'')\n' ...
        '    Check a Homebrew installation under userpath without installing.\n' ...
        '  libis(''setup'',''macos-brew'',''parent'',userpath,''overwrite'',''batch'')\n' ...
        '    Install and select the copy. Replace supplied files without prompting.\n' ...
        '  libis(''copy'',''parent'',tempdir,''overwrite'',''dry-run'')\n' ...
        '    Preview the arguments for a temporary copy. No files are written.\n' ...
        '  libis(''build'',''release'',''R2026b'',''check'',''verbose'')\n' ...
        '    Check R2026b build prerequisites with diagnostics. Do not build.\n' ...
        '  libis(''status'',''fresh'',''verbose'')\n' ...
        '    Inspect a fresh MATLAB session with diagnostics.\n' ...
        '  libis(''help'',''ja'',''full'')\n' ...
        '    List all options in Japanese.\n']);
end
% END GENERATED HELP
end

function value=as_text(value)
% Accept nonblank scalar text without NUL, LF or CR and return a character row.
assert((ischar(value) && isrow(value)) || ...
    (isstring(value) && isscalar(value) && ~ismissing(value)), 'Expected scalar text.');
value=char(value);
assert(~isempty(strtrim(value)) && ~any(ismember(value,char([0 10 13]))),'Invalid text argument.');
end

function [profile,options,inspect,manage]=parse_arguments(action,varargin)
spec=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'setup','commands.json')));
assert(any(strcmp(action,spec.actions)),'Unknown operation. Run libis for help.');
args=cellfun(@as_text,varargin,'UniformOutput',false);
% Split positional arguments once. Normalize only at option boundaries below.
names=[spec.values(:);spec.modes(:);spec.plans(:);spec.switches(:)];
first=find(startsWith(args,'--') | ismember(args,names),1);
if isempty(first), first=numel(args)+1; end
options=args(first:end);
args=args(1:first-1);
profile='auto';
manage=any(strcmp(action,spec.confirm));
if ~isempty(args) && ~(any(strcmp(action,spec.destination)) && absolute_path(args{1})) && isempty(regexp(args{1},'^R20[0-9]{2}[ab]$','once'))
    profile=args{1};args(1)=[];
end
if ~strcmp(profile,'auto')
    profiles=dir(fullfile(fileparts(mfilename('fullpath')),'setup','profiles','*.json'));
    assert(any(strcmp([profile '.json'],{profiles(~[profiles.isdir]).name})),'Unknown profile.');
end
if ~isempty(args) && any(strcmp(action,spec.build))
    assert(~isempty(regexp(args{1},'^R20[0-9]{2}[ab]$','once')),'Expected release such as R2026b.');
    options=[{'--release',args{1}},options];args(1)=[];
end
if ~isempty(args)
    assert(isscalar(args) && any(strcmp(action,spec.destination)) && absolute_path(args{1}), ...
        'Expected one absolute destination.');
    options=[{'--dest',args{1}},options];
end
% Keep the parent MATLAB executable fixed. Python validates the final argv.
exe=fullfile(matlabroot,'bin','matlab');
if ispc, exe=[exe '.exe']; end
values=strcat('--',spec.values);
modes=strcat('--',spec.modes(:));
plans=strcat('--',spec.plans(:));
switches=[modes;plans;strcat('--',spec.switches(:))];
flags={};i=1;
while i<=numel(options)
    flag=options{i};
    if ~startsWith(flag,'--'),flag=['--' flag];end
    options{i}=flag;
    name=flag(3:end);
    if isfield(spec.optionGroups,name)
        allowed=spec.(spec.optionGroups.(name));
        assert(any(strcmp(action,allowed)),'%s requires %s.',name,strjoin(allowed,' or '));
    end
    assert(~any(strcmp(flag,flags)),'Duplicate option.');
    flags{end+1}=flag;
    if any(strcmp(flag,values))
        i=i+1;
        assert(i<=numel(options) && ~startsWith(options{i},'--'),'Missing option value.');
        if strcmp(flag,'--matlab')
            assert(strcmp(options{i},exe),'Use the current MATLAB executable.');
        end
    else
        assert(any(strcmp(flag,switches)), ...
            'Unknown option. Use separate option and value arguments.');
    end
    i=i+1;
end
if ~any(strcmp(flags,'--matlab')),options=[options,{'--matlab',exe}];end
assert(sum(ismember(flags,modes))<=1 && sum(ismember(flags,plans))<=1, ...
    'Choose one mode and one inspection option.');
assert(~all(ismember({'--dest','--parent'},flags)),'Choose one destination.');
inspect=any(ismember(flags,plans));
if manage && ~inspect
    assert(~batchStartupOptionUsed && ~any(strcmp(flags,'--batch')),'Confirmation requires interactive MATLAB.');
end
manage=manage && ~any(strcmp(flags,'--dry-run'));
if manage && ~any(strcmp(flags,'--dest'))
    assert(~isappdata(0,'libisActiveGateway') && ~isappdata(0,'libisCleanupPending'), ...
        'libis:busy','Stop libis or restart MATLAB first.');
    assert(~batchStartupOptionUsed && ~any(strcmp(flags,'--batch')),'Specify an absolute path.');
    assert(~any(strcmp(flags,'--gui')) || usejava('desktop'),'GUI unavailable.');
    if usejava('desktop') && ~any(strcmp(flags,'--console'))
        folder=uigetdir(pwd,['libis ' action]);
    else
        folder=strtrim(input(['Absolute folder for ' action ' (empty cancels): '],'s'));
    end
    assert(ischar(folder) && ~isempty(folder),'libis:cancel','Cancelled.');
    options=[options,{'--dest',folder}];
end
if any(strcmp(action,spec.placement)) && ~inspect && ~any(ismember(flags,{'--parent','--dest','--batch'}))
    if batchStartupOptionUsed
        assert(~any(ismember(flags,{'--console','--gui'})),'Interactive input unavailable in batch mode.');
        options{end+1}='--batch';
    else
        paths=strsplit(userpath,pathsep);
        paths=paths(~cellfun('isempty',paths));
        initial='';
        if isscalar(paths) && isfolder(paths{1}),initial=paths{1};end
        if ~any(strcmp(flags,'--console')) && usejava('desktop')
            parent=uigetdir(initial,'Select parent for libis');
            if isequal(parent,0),error('libis:cancel','Installation cancelled.');end
        else
            prompt=sprintf('Parent for libis [%s] (q: cancel): ',initial);
            if ismac && ~usejava('desktop') && usejava('jvm')
                % On macOS, input() can repeat the prompt indefinitely at EOF.
                fprintf('%s',prompt);
                reader=java.io.BufferedReader(java.io.InputStreamReader(java.lang.System.in,'UTF-8'));
                line=reader.readLine();
                assert(isa(line,'java.lang.String'),'libis:cancel','No input. Specify dest or batch.');
                parent=strtrim(char(line));
            else
                parent=strtrim(input(prompt,'s'));
            end
            if strcmpi(parent,'q'),error('libis:cancel','Installation cancelled.');end
            if isempty(parent),parent=initial;end
        end
        assert(~isempty(parent),'Specify parent or dest.');
        options=[options,{'--parent',parent}];
    end
end
end

function info=management_info()
    assert(~isappdata(0,'libisCleanupPending') && ~isappdata(0,'libisProfileLease') && ...
        ~isappdata(0,'libisSharedRuntime'),'libis:cleanup','Stop libis or restart MATLAB first.');
    info=struct('release',version('-release'),'arch',computer('arch'),'extension',mexext, ...
        'userpath',userpath,'gateway',which('multi_mex'),'setup',which('libis_setup'), ...
        'multi',which('multi'),'active',isappdata(0,'libisActiveGateway'));
    info.startups=which('startup','-all');
    assert(~info.active && isempty(info.gateway) && isempty(info.setup) && isempty(info.multi), ...
        'libis:busy','Save and clear multi values and stop libis first.');
end

function run_command(profile,action,options,inspect,manage)
% Pass untrusted arguments as data, never as shell text.
if isappdata(0,'libisActiveGateway') && ismember(string(action),["build","setup","update","uninstall"]) ...
        && ~inspect
    error('Restart without an active gateway first.');
end
old=getenv('LIBIS_MATLAB_COMMAND');
restore=onCleanup(@() setenv('LIBIS_MATLAB_COMMAND',old));
args=[{profile,action},options];
assert(strcmp(pwd,fileparts(mfilename('fullpath'))),'Run from the libis source root.');
if ispc
    command='python -B setup/setup.py --from-matlab';
else
    command='python3 -B setup/setup.py --from-matlab';
end
if manage
    info=management_info();
    request.info=info;request.approval='';request.args=args;
    request.preparing=~inspect;
    if ~inspect,request.args{end+1}='--check';end
    setenv('LIBIS_MATLAB_COMMAND',jsonencode(request));
    [code,msg]=system(command);
    marker='(?m)^LIBIS_PLAN=([a-f0-9]{64}|unchanged)\r?$';
    tokens=regexp(msg,marker,'tokens');
    fprintf('%s',regexprep(msg,marker,''));
    assert(code==0 && isscalar(tokens) && numel(strfind(msg,'LIBIS_PLAN='))==1, ...
        'libis:inspection','Inspection failed or ambiguous response.');
    token=tokens{1}{1};
    if inspect || strcmp(token,'unchanged'),return;end
    answer=input(sprintf('Type ''%s'' to confirm (Enter cancels): ',action),'s');
    assert(strcmp(answer,action),'libis:cancel','Cancelled.');
    request.info=management_info();
    assert(isequal(info,request.info),'libis:changed','Session changed. Review again.');
    request.preparing=false;request.approval=token;request.args=args;
    setenv('LIBIS_MATLAB_COMMAND',jsonencode(request));
else
    setenv('LIBIS_MATLAB_COMMAND',jsonencode(args));
end
code=system(command);
assert(code==0,'libis command failed.');
end

function activate_local(root)
% Activate the requested tree or this source root using the matching setup helper.
source=fileparts(mfilename('fullpath'));
if isempty(root), root=source; end
folder=fullfile(source,'setup');
if ~any(strcmp(strsplit(path,pathsep),folder))
    temporary=onCleanup(@() rmpath(folder));
    addpath(folder);
end
assert(strcmp(which('libis_activate'),fullfile(folder,'libis_activate.m')), ...
    'Unexpected libis_activate. Check which libis_activate -all.');
libis_activate(root,true,source);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

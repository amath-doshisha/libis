function libis(varargin)
%LIBIS Manage libis from the source root.
%   LIBIS('start') activates the current build in this MATLAB session.
%   LIBIS('setup','macos-brew','R2026b') builds and registers a new copy.
%   LIBIS or LIBIS('help') lists operations without changing settings.
if nargin==0 || (nargin==1 && isequal(as_text(varargin{1}),'help'))
    show_help();
    return
end
[action,profile,release,destination]=parse_arguments(varargin{:});
if strcmp(action,'start')
    activate_local(destination);
    return
end
run_command(profile,action,release,destination);
if strcmp(action,'build')
    activate_local('');
end
end

function show_help()
disp('Usage: libis(action, ...) from the source root')
disp('  start [destination]                 Activate in this session')
disp('  build [profile] release             Build and activate')
disp('  setup | update [profile] release    Install a new copy or update one')
disp('  copy [profile]                      Copy runtime files')
disp('  install [profile]                   Copy and register startup')
disp('  enable | disable [profile]          Register or disable startup')
disp('  uninstall [profile]                 Remove an unchanged copy')
disp('  status [profile]                    Inspect a fresh session')
disp('For setup, update, copy, install, enable or uninstall with a destination,')
disp('supply the profile first and append the absolute path.')
disp('For start, pass only the optional absolute path.')
disp("Examples: libis('start'), libis('status'), libis('setup','macos-brew','R2026b')")
end

function value=as_text(value)
assert((ischar(value) && isrow(value)) || ...
    (isstring(value) && isscalar(value) && ~ismissing(value)), 'Expected scalar text.');
value=char(value);
assert(~isempty(strtrim(value)) && ~any(ismember(value,char([0 10 13]))),'Invalid text argument.');
end

function [action,profile,release,destination]=parse_arguments(action,varargin)
action=as_text(action);
args=cellfun(@as_text,varargin,'UniformOutput',false);
profile='auto';
release='';
destination='';
switch action
    case 'start'
        narginchk(1,2);
        if ~isempty(args), destination=args{1}; end
    case {'build','setup','update'}
        narginchk(2,4-double(strcmp(action,'build')));
        if isscalar(args)
            release=args{1};
        else
            profile=args{1};
            release=args{2};
            if numel(args)==3, destination=args{3}; end
        end
        assert(~isempty(regexp(release,'^R20[0-9]{2}[ab]$','once')),'Expected release such as R2026b.');
    case {'copy','install','enable','uninstall','status','disable'}
        narginchk(1,3-double(any(strcmp(action,{'status','disable'}))));
        if ~isempty(args), profile=args{1}; end
        if numel(args)==2, destination=args{2}; end
    otherwise
        error('Unknown operation. Run libis for help.');
end
assert(any(strcmp(profile,{'auto','macos','macos-brew','linux','windows-msvc', ...
    'windows-ucrt64','windows-clang64'})),'Unknown profile.');
if ~isempty(destination)
    target=java.io.File(destination);
    assert(target.isAbsolute(),'Expected an absolute destination.');
end
end

function run_command(profile,action,release,destination)
% Pass untrusted arguments as data, never as shell text.
if isappdata(0,'libisActiveGateway') && ismember(string(action),["build","setup","update","uninstall"])
    error('Restart without an active gateway first.');
end
old=getenv('LIBIS_MATLAB_COMMAND');
restore=onCleanup(@() setenv('LIBIS_MATLAB_COMMAND',old));
args={char(profile),char(action),'--batch','--matlab',fullfile(matlabroot,'bin','matlab')};
if strlength(release)>0, args=[args {'--release',char(release)}]; end
if strlength(destination)>0, args=[args {'--dest',char(destination)}]; end
setenv('LIBIS_MATLAB_COMMAND',jsonencode(args));
assert(strcmp(pwd,fileparts(mfilename('fullpath'))),'Run from the libis source root.');
if ispc
    code=system('python -B setup/setup.py --from-matlab');
else
    code=system('python3 -B setup/setup.py --from-matlab');
end
assert(code==0,'libis command failed.');
end

function activate_local(root)
source=fileparts(mfilename('fullpath'));
if isempty(root), root=source; end
folder=fullfile(source,'setup');
if ~any(strcmp(strsplit(path,pathsep),folder))
    temporary=onCleanup(@() rmpath(folder));
    addpath(folder);
end
assert(strcmp(which('libis_activate'),fullfile(folder,'libis_activate.m')), ...
    'Unexpected libis_activate. Check which libis_activate -all.');
libis_activate(root,true);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

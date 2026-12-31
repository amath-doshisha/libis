function test_activation_paths()
% Run in a fresh MATLAB session. All test gateways are simulated with M-files.
source=fileparts(fileparts(fileparts(mfilename('fullpath'))));
key='libisActiveGateway';
assert(~isappdata(0,key) && ~isappdata(0,'libisTestPathFailure'),'Use an inactive MATLAB session.');
before=path;
here=pwd;
tmp=tempname;
mkdir(tmp);
cleanup=onCleanup(@() finish(tmp,here,before,key));
cd(source);
folder=fullfile(source,'setup');
if present(folder), rmpath(folder); end
a=fixture(tmp,'first',source);
b=fixture(tmp,'second',source);
initial=path;
missing=fullfile(tmp,'missing');
expect_failure(missing,'libis:missingSetup');
% A mismatched expectation must preserve the original exception.
try
    expect_failure(missing,'libis:shadow');
    error('libis:testFalsePass','Unexpected error was swallowed.');
catch err
    if ~strcmp(err.identifier,'libis:missingSetup'), rethrow(err); end
end
assert(strcmp(path,initial) && ~isappdata(0,key));
libis('start',a);
assert(~present(folder) && present(fullfile(a,'matlab','bin')));
active=getappdata(0,key);
loaded=path;
expect_failure(b,'libis:shadow');
assert(strcmp(path,loaded) && isequal(getappdata(0,key),active));
setappdata(0,'libisTestPathFailure',true);
% A simulated gateway cannot pass the public active-session check.
% Exercise the activation guard directly with a pre-existing selection.
addpath(folder);
activate=@libis_activate;
rmpath(folder);
expect_failure(a,'libis:testDoctor',activate);
rmappdata(0,'libisTestPathFailure');
assert(strcmp(path,loaded) && isequal(getappdata(0,key),active));
libis_unsetup();
assert(strcmp(path,initial));
% A missing interactive launcher must roll back even after a valid trace.
expect_failure(a,'libis:missingLauncher',@(root,manual) activate(root,manual,tmp));
assert(strcmp(path,initial) && ~isappdata(0,key));
addpath(folder,'-end');
userFolder=fullfile(tmp,'user');
mkdir(userFolder);
addpath(userFolder);
saved=path;
setappdata(0,'libisTestPathFailure',true);
expect_failure(b,'libis:testDoctor');
assert(strcmp(path,saved) && ~isappdata(0,key));
rmappdata(0,'libisTestPathFailure');
libis('start',b);
assert(present(folder) && present(userFolder));
libis_unsetup();
assert(strcmp(path,saved));
end

function value=present(folder)
value=any(strcmp(strsplit(path,pathsep),folder));
end

function expect_failure(root,expected,activate)
try
    if nargin==3
        activate(root,true);
    else
        libis('start',root);
    end
catch err
    if ~strcmp(err.identifier,expected)
        rethrow(err);
    end
    return
end
error('libis:testNoFailure','Expected %s when activating %s.',expected,root);
end

function root=fixture(tmp,name,source)
root=fullfile(tmp,name);
base=fullfile(root,'matlab','bin');
mkdir(base);
mkdir(fullfile(root,'build'));
copyfile(fullfile(source,'matlab','bin','libis_unsetup.m'),base);
write_file(base,'libis_setup', {
    'function [f,deps]=libis_setup(varargin)'
    'base=fileparts(mfilename(''fullpath''));'
    'folder=fullfile(fileparts(fileparts(base)),''build'');'
    'addpath(folder);'
    'setappdata(0,''libisActiveGateway'',struct(''base'',base,''folders'',{{folder}}));'
    'f=libis_check();libis_doctor();deps=[];'
    'end'});
write_file(base,'libis_check', {
    'function f=libis_check()'
    'a=getappdata(0,''libisActiveGateway'');'
    'f=fullfile(a.folders{1},''fixture'');'
    'end'});
write_file(base,'libis_doctor', {
    'function libis_doctor()'
    'assert(~isappdata(0,''libisTestPathFailure''),''libis:testDoctor'',''fixture failure'');'
    'end'});
write_file(base,'multi',{'function x=multi(x)','end'});
rehash;
end

function write_file(base,name,lines)
fid=fopen(fullfile(base,[name '.m']),'w');
assert(fid>=0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',lines{:});
end

function finish(tmp,here,before,key)
cd(here);
path(before);
if isappdata(0,key), rmappdata(0,key); end
if isappdata(0,'libisTestPathFailure'), rmappdata(0,'libisTestPathFailure'); end
rmdir(tmp,'s');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

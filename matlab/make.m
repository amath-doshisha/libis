function make(api,stable,options)
% MAKE Build, activate and check a local gateway, retaining the previous build.
%   make(api,stable,options) defaults to R2018a, LIBIS_MATLAB_STABLE and
%   an empty options struct. Detach any active gateway before building.
if nargin<1, api='R2018a'; end
if nargin<2, stable=''; end
if nargin<3, options=struct(); end
api=validatestring(api,{'R2017b','R2018a'});
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab','bin'));
libis_stable(stable);
extra=libis_cmake_options(options);
assert(~isappdata(0,'libisActiveGateway'),'libis:busy', ...
    'Save work, clear multi objects and restart MATLAB without automatic setup before rebuilding.');
libis_build_check(options,api);
parent=fullfile(root,'build');
if ~isfolder(parent), mkdir(parent); end
build=tempname(parent);
mkdir(build);
cleanup=onCleanup(@() rmdir(build,'s'));
args=sprintf(['cmake -S "%s" -B "%s" -DCMAKE_BUILD_TYPE=Release ' ...
    '-DMatlab_ROOT_DIR="%s" -DLIBIS_BUILD_MEX=ON -DLIBIS_MEX_API=%s ' ...
    '-DBUILD_TESTING=OFF -DBUILD_SHARED_LIBS=OFF'],root,build,matlabroot,api);
if system([args extra])~=0, error('libis:configure','CMake configuration failed.'); end
if system(sprintf('cmake --build "%s" --config Release --target multi_mex',build))~=0
    error('libis:build','MEX build failed.');
end
leaf=['multi_mex.' mexext];
file=fullfile(build,leaf);
if isfile(fullfile(build,'Release',leaf)), file=fullfile(build,'Release',leaf); end
assert(isfile(file),'Gateway missing.');
next=fullfile(build,'tested');
mkdir(next);
copyfile(file,fullfile(next,leaf));
if ~ispc
    helper=fullfile(root,'matlab','tools','local_dependencies.py');
    assert(system(sprintf('python3 -B "%s" "%s"',helper,build))==0,'Cannot stage selected libraries.');
end
libis_identity(fullfile(next,leaf),'record-local');
dest=fullfile(parent,['mex-R' version('-release') '-' mexext '-' api]);
backup=tempname(parent);
clear multi_mex
had=isfolder(dest);
if had, movefile(dest,backup); end
try
    movefile(next,dest);
    [gateway,deps]=libis_setup('local',api);
    info=libis_identity(gateway);
    compiler=strtrim(fileread(fullfile(build,'libis-mex-compiler.txt')));
    record=struct('scope','local-only','release',['R' version('-release')],'version',version, ...
        'extension',mexext,'api',api,'architecture',computer('arch'),'compiler',compiler, ...
        'createdUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
        'gateway',info.gateway,'classHash',info.classHash, ...
        'GMP',deps.gmp_version,'MPFR',deps.mpfr_version);
    fid=fopen(fullfile(dest,'libis-local-build.json'),'wt','n','UTF-8');
    assert(fid>=0,'Cannot write local build record.');
    closeRecord=onCleanup(@() fclose(fid));
    assert(fprintf(fid,'%s\n',jsonencode(record))>0,'Cannot write local build record.');
    clear closeRecord
catch err
    if isappdata(0,'libisActiveGateway'), libis_unsetup; end
    clear multi_mex
    try
        if isfolder(dest), movefile(dest,fullfile(build,'rejected')); end
        if had, movefile(backup,dest); end
    catch recovery
        error('libis:recovery','%s. Recovery failed: %s. Previous build: %s. Restart MATLAB and restore to %s.', ...
            err.message,recovery.message,backup,dest);
    end
    rethrow(err)
end
if had, fprintf('Previous build retained at %s\n',backup); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

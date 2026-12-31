function ok=libis_build_check(options,api)
% LIBIS_BUILD_CHECK Check the source installation without generating a gateway.
%   ok=libis_build_check(options,api) defaults to struct() and R2018a.
%   A failed prerequisite check raises an error when no output is requested.
if nargin<1, options=struct(); end
if nargin<2, api='R2018a'; end
api=validatestring(api,{'R2017b','R2018a'});
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
extra=libis_cmake_options(options);
fprintf('MATLAB %s / %s / %s\n',version,computer('arch'),mexext);
issues={};
if ispc
    tools={'where cmake','where llvm-nm','where llvm-readobj'};
    python='python';
else
    python='python3';
    tools={'command -v cmake'};
    if ismac
        tools=[tools {'command -v otool','command -v install_name_tool','command -v codesign','command -v nm'}];
    else
        tools=[tools {'command -v llvm-nm','command -v llvm-readobj'}];
    end
end
for k=1:numel(tools)
    if system(tools{k})~=0, issues{end+1}=tools{k}; end
end
if system([python ' -c "import sys;sys.exit(sys.version_info[:2] < (3, 9) or sys.version_info.major != 3)"'])~=0
    fprintf(2,'Missing prerequisite: Python 3.9 or later in the Python 3 series.\n');
    ok=false;
    if nargout==0, error('libis:prerequisites','Python 3.9+ required.'); end
    return
end
for name={'CMakeLists.txt','matlab/make.m','matlab/multi_mex.c','cmake/Dependencies.cmake','src/sources.txt'}
    if ~isfile(fullfile(root,name{1})), issues{end+1}=name{1}; end
end
try
    verify=sprintf('%s -B "%s" verify --build-inputs',python,fullfile(root,'cmake','distribution','master.py'));
    assert(system(verify)==0,'Source verification failed');
    tmp=tempname(root);
    [created,msg]=mkdir(tmp);
    assert(created,msg);
    cleanup=onCleanup(@() rmdir(tmp,'s'));
    cmd=sprintf('cmake -S "%s" -B "%s" -DBUILD_TESTING=OFF -DLIBIS_BUILD_MEX=ON -DLIBIS_MEX_API=%s -DMatlab_ROOT_DIR="%s" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF',root,tmp,api,matlabroot);
    if system([cmd extra])~=0, issues{end+1}='CMake configuration: check compiler, MATLAB, GMP and MPFR'; end
catch err
    issues{end+1}=err.message;
end
ok=isempty(issues);
if ok
    disp('Build prerequisites OK')
else
    fprintf(2,'Check the following requirements:\n');
    for k=1:numel(issues), fprintf(2,'  %s\n',issues{k}); end
    if nargout==0, error('libis:prerequisites','Incomplete build environment.'); end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

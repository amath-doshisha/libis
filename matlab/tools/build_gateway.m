function file=build_gateway(target,api,includes,mpfr,gmp,stable)
% BUILD_GATEWAY Build one native gateway against a saved libis archive.
% target is relative to lib/, e.g. macos/arm64/appleclang.
% includes is a cell array of include directories. Use absolute paths.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'matlab','bin'));
if nargin<6, stable=''; end
libis_stable(stable);
api=validatestring(api,{'R2017b','R2018a'});
targets=splitlines(string(fileread(fullfile(root,'cmake','distribution','targets.txt'))));
assert(any(strcmp(target,targets)),'Unknown libis target.');
parts=strsplit(char(target),'/');
name=parts{3};
if strcmp(parts{2},'universal2'), name='universal'; end
archive='libis.a';
if ismember(string(name),["msvc","clang-cl"]), archive='libis.lib'; end
lib=fullfile(root,'lib',parts{:},archive);
assert(isfile(lib) && isfile(mpfr) && isfile(gmp),'Missing native library.');
folder=fullfile(root,'matlab','bin',['R' version('-release')],mexext,name,api);
if ~isfolder(folder), mkdir(folder); end
file=fullfile(folder,['multi_mex.' mexext]);
assert(~isfile(file) && ~isfile(fullfile(folder,'libis-build.json')), ...
    'libis:exists','Use a new staging tree. Existing output will not be overwritten.');
flags=cellfun(@(s) ['-I' s],includes,'UniformOutput',false);
if ismac
    assert(endsWith(string(mpfr),'.dylib') && endsWith(string(gmp),'.dylib'), ...
        'libis:linkage','macOS MEX requires shared MPFR and GMP.');
    flags{end+1}='LDFLAGS=$LDFLAGS -Wl,-headerpad_max_install_names';
end
if ispc
    assert(all(endsWith(lower(string({mpfr,gmp})),{'.lib','.dll.a'})), ...
        'libis:linkage','Supply import libraries, not DLLs or static .a archives.');
elseif isunix && ~ismac
    assert(all(cellfun(@(p) ~isempty(regexp(p,'\.so(\.[0-9]+)*$','once')),{mpfr,gmp})), ...
        'libis:linkage','Supply shared MPFR and GMP.');
    flags{end+1}='-ldl';
end
work=tempname(folder);
mkdir(work);
removeWork=onCleanup(@() rmdir(work,'s'));
candidate=fullfile(work,['multi_mex.' mexext]);
clear multi_mex
mex(['-' api],'-outdir',work,['-I' fullfile(root,'include')],flags{:}, ...
    fullfile(root,'matlab','multi_mex.c'),lib,mpfr,gmp);
assert(isfile(candidate),'Missing MEX output.');
if ismac
    checker=fullfile(root,'matlab','tools','macos_links.py');
    old=setenv_for_check(checker,candidate);
    status=system('python3 -B "$LIBIS_LINK_CHECK" --fix "$LIBIS_LINK_FILE"');
    clear old
    assert(status==0,'libis:linkage','macOS MEX linkage validation failed.');
else
    checker=fullfile(root,'matlab','tools','native_links.py');
    old=setenv_for_check(checker,candidate);
    if ispc
        oldImports=save_imports(gmp,mpfr);
        cmd='python -B "%LIBIS_LINK_CHECK%" "%LIBIS_LINK_FILE%" --imports "%LIBIS_GMP_IMPORT%" "%LIBIS_MPFR_IMPORT%"';
    else
        cmd='python3 -B "$LIBIS_LINK_CHECK" "$LIBIS_LINK_FILE"';
    end
    status=system([cmd ' --variant ' name]);
    clear oldImports
    clear old
    assert(status==0,'libis:linkage','MEX linkage validation failed.');
end
movefile(candidate,file);
libis_identity(file,'record');
end

function cleanup=setenv_for_check(checker,file)
a=getenv('LIBIS_LINK_CHECK');
b=getenv('LIBIS_LINK_FILE');
cleanup=onCleanup(@() restore(a,b));
setenv('LIBIS_LINK_CHECK',checker);
setenv('LIBIS_LINK_FILE',file);
end

function cleanup=save_imports(gmp,mpfr)
a=getenv('LIBIS_GMP_IMPORT');
b=getenv('LIBIS_MPFR_IMPORT');
cleanup=onCleanup(@() restore_imports(a,b));
setenv('LIBIS_GMP_IMPORT',gmp);
setenv('LIBIS_MPFR_IMPORT',mpfr);
end

function restore_imports(a,b)
setenv('LIBIS_GMP_IMPORT',a);
setenv('LIBIS_MPFR_IMPORT',b);
end

function restore(a,b)
setenv('LIBIS_LINK_CHECK',a);
setenv('LIBIS_LINK_FILE',b);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

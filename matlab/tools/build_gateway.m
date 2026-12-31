function file=build_gateway(target,api,includes,mpfr,gmp,stable)
% BUILD_GATEWAY Build one native gateway against a saved libis archive.
% target is relative to lib/, e.g. macos/arm64/appleclang.
% includes is a cell array of include directories. Use absolute paths.
% Pass MPFR before GMP. Use shared libraries on macOS/Linux and import
% libraries on Windows. The archive target does not select the MEX compiler.
% Return the checked MEX path in a new staging tree.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'matlab','bin'));
if nargin<6, stable=''; end
libis_stable(stable);
paths=libis_gateway_paths(root,target,api);
api=paths.api;
name=paths.variant;
lib=paths.archive;
file=paths.file;
folder=fileparts(file);
assert(ispc==strcmp(paths.platform,'windows') && ismac==strcmp(paths.platform,'macos'), ...
    'libis:target','Archive target does not match this platform: %s',target);
assert(isfile(lib) && isfile(mpfr) && isfile(gmp),'Missing native library.');
flags=cellfun(@(s) ['-I' s],includes,'UniformOutput',false);
if ismac
    assert(endsWith(string(mpfr),'.dylib') && endsWith(string(gmp),'.dylib'), ...
        'libis:linkage','macOS MEX requires shared MPFR and GMP.');
    flags{end+1}='LDFLAGS=$LDFLAGS -Wl,-headerpad_max_install_names';
end
if ispc
    compiler=libis_compiler_id(mex.getCompilerConfigurations('C','Selected'));
    fprintf('Archive %s | MEX C %s %s\n',target,compiler.name,compiler.version);
    % MSVC syntax depends on the MEX driver, not the archive producer.
    if contains(compiler.name,'Microsoft Visual C++','IgnoreCase',true)
        % A MinGW system include directory shadows the Windows SDK headers.
        assert(~any(cellfun(@(p) isfile(fullfile(p,'_mingw.h')) && ...
            isfile(fullfile(p,'winnt.h')),includes)), ...
            'libis:compiler','MinGW system headers conflict with MSVC. Use MSVC-compatible include paths.');
        flags{end+1}='COMPFLAGS=$COMPFLAGS /std:c11 /utf-8';
    end
    assert(all(endsWith(lower(string({mpfr,gmp})),{'.lib','.dll.a'})), ...
        'libis:linkage','Supply import libraries, not DLLs or static .a archives.');
elseif isunix && ~ismac
    assert(all(cellfun(@(p) ~isempty(regexp(p,'\.so(\.[0-9]+)*$','once')),{mpfr,gmp})), ...
        'libis:linkage','Supply shared MPFR and GMP.');
    flags{end+1}='-ldl';
end
if ~isfolder(folder), mkdir(folder); end
work=tempname(folder);
[ok,msg,id]=mkdir(work);
assert(ok && isempty(id),'libis:build','Cannot create build workspace: %s',msg);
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
libis_identity(candidate,'record');
info=libis_identity(candidate);
publish_gateway(candidate,root,target,paths,info.gateway);
end

function publish_gateway(candidate,root,target,paths,expected)
% Publish only verified files. An existing destination must never be replaced.
% Recheck all three destinations after compilation, including acceptance.json.
assert(isequal(paths,libis_gateway_paths(root,target,paths.api)), ...
    'libis:target','Gateway paths changed during the build.');
file=paths.file;
stamp=paths.record;
record=fullfile(fileparts(candidate),'libis-build.json');
% Keep a second name for the original file, even after a Windows move.
if ispc
    % The native link checker already requires Python. Windows may lack Java.
    cleanup=setenv_for_check(candidate,file);
    prefix=['python -B -c "import os,sys; src=os.environ[''LIBIS_LINK_CHECK'']; ' ...
        'dst=os.environ[''LIBIS_LINK_FILE'']; witness=src+''.witness''; '];
    [linkStatus,~]=system([prefix 'os.link(src,witness)"']);
end
libis_publish_file(candidate,file);
try
    libis_publish_file(record,stamp);
catch failure
    try
        % Do not retract a different gateway supplied by another writer.
        if ispc
            assert(linkStatus==0,'Could not create the gateway ownership link.');
            [status,~]=system([prefix 'sys.exit(os.path.islink(dst) or not os.path.samefile(dst,witness))"']);
            assert(status==0,'Gateway changed or ownership cannot be verified.');
        else
            path=java.io.File(file).toPath();
            assert(~java.nio.file.Files.isSymbolicLink(path) && ...
                java.nio.file.Files.isSameFile(path,java.io.File(candidate).toPath()), ...
                'Gateway changed or ownership cannot be verified.');
        end
        current=libis_sha256(libis_read_bytes(file,'libis:recovery','Cannot read %s'));
        assert(strcmp(current,expected),'Gateway contents changed during publication.');
        if ispc
            System.IO.File.Move(file,candidate);
        else
            java.nio.file.Files.delete(path);
        end
    catch recovery
        error('libis:recovery','%s. Could not retract %s: %s',failure.message,file,recovery.message);
    end
    rethrow(failure)
end
end

function cleanup=setenv_for_check(checker,file)
% Export checker and candidate paths for the lifetime of cleanup.
cleanup=export_pair('LIBIS_LINK_CHECK','LIBIS_LINK_FILE',checker,file,@restore);
end

function cleanup=save_imports(gmp,mpfr)
% Export Windows import paths until the cleanup object is released.
cleanup=export_pair('LIBIS_GMP_IMPORT','LIBIS_MPFR_IMPORT',gmp,mpfr,@restore_imports);
end

function cleanup=export_pair(first,second,x,y,reset)
% Install the cleanup before either write, including a failed second write.
a=getenv(first);
b=getenv(second);
cleanup=onCleanup(@() reset(a,b));
setenv(first,x);
setenv(second,y);
end

function restore_imports(a,b)
% Restore the GMP and MPFR import library settings, in that order.
setenv('LIBIS_GMP_IMPORT',a);
setenv('LIBIS_MPFR_IMPORT',b);
end

function restore(a,b)
% Restore checker and candidate paths in the original order.
setenv('LIBIS_LINK_CHECK',a);
setenv('LIBIS_LINK_FILE',b);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

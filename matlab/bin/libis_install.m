function destination=libis_install(destination)
% LIBIS_INSTALL Copy the active local build to a new folder on this machine.
% Run after make or libis_setup('local',api). Does not edit startup or path.
% Supply a new absolute path outside the source tree with an existing parent.
% Run libis('start') from the installed directory. No personal settings are copied.
% Requires the JVM. On macOS and Linux the copy links to external providers.
arguments
    destination (1,1) string
end
assert(usejava('jvm'),'libis:jvm','Start MATLAB with the JVM enabled.');
assert(strlength(destination)>0 && ~contains(destination,pathsep), ...
    'libis:destination','Specify one new directory.');
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
dest=java.io.File(char(destination));
assert(dest.isAbsolute() && ~dest.exists() && ~java.nio.file.Files.isSymbolicLink(dest.toPath()), ...
    'libis:destination','Use a new absolute destination, not an existing file or link.');
parent=dest.getParentFile();
assert(parent.isDirectory(),'libis:destination','Create the parent directory first.');
base=java.io.File(root).toPath().toRealPath(javaArray('java.nio.file.LinkOption',0));
assert(~parent.toPath().toRealPath(javaArray('java.nio.file.LinkOption',0)).startsWith(base), ...
    'libis:destination','Install outside the source tree.');
gateway=which('multi_mex');
assert(~isempty(gateway) && isfile(fullfile(root,'matlab','runtime.sha256')), ...
    'libis:local','Activate a local source build first.');
folder=fileparts(gateway);
record='libis-local-build.json';
assert(isfile(fullfile(folder,record)),'libis:local','Missing local build record. Rebuild from source.');
data=jsondecode(fileread(fullfile(folder,record)));
api=validatestring(data.api,{'R2017b','R2018a'});
relative=fullfile('build',['mex-R' version('-release') '-' mexext '-' api]);
assert(strcmp(folder,fullfile(root,relative)) && strcmp(data.scope,'local-only') && ...
    strcmp(data.release,['R' version('-release')]) && strcmp(data.extension,mexext) && ...
    strcmp(data.architecture,computer('arch')),'libis:local','Select the matching local build.');
libis_doctor;
identity=libis_identity(gateway);
assert(strcmp(data.gateway,identity.gateway) && strcmp(data.classHash,identity.classHash), ...
    'libis:identity','Local build record mismatch.');

% Publish only a complete, checked tree. Never merge with another install.
stage=tempname(char(parent.getCanonicalPath()));
assert(java.io.File(stage).mkdir(),'libis:destination','Cannot create staging folder.');
cleanup=onCleanup(@() discard(stage));
manifest='matlab/runtime.sha256';
copyChecked(root,stage,manifest);
lines=splitlines(string(fileread(fullfile(stage,manifest))));
for line=lines(:).'
    if line=="", continue; end
    name=extractAfter(line,66);
    assert(~isempty(regexp(char(name),'^(matlab/(@multi/|bin/)?|samples/matlab/|test/matlab/)[a-zA-Z0-9_]+\.m$','once')), ...
        'libis:manifest','Unexpected runtime entry: %s',name);
    copyChecked(root,stage,char(name));
end
for name={'libis.m','LICENSE','NOTICE.md','NOTICE.ja.md','THIRD-PARTY.md','THIRD-PARTY.ja.md', ...
        'matlab/DISTRIBUTION.md','matlab/DISTRIBUTION.ja.md'}
    copyChecked(root,stage,name{1});
end
for name={'GPL-3.0.txt','LGPL-3.0.txt','MT19937.txt','GeneralHashFunctions.txt','README.md','README.ja.md'}
    copyChecked(fullfile(root,'cmake'),stage,fullfile('licenses',name{1}));
end
for name={['multi_mex.' mexext],'libis-build.json',record}
    copyChecked(root,stage,fullfile(relative,name{1}));
end
if ~ispc
    % Recreate the provider links. Do not embed third-party libraries.
    deps=fullfile(stage,relative,'libis-deps');
    mkdir(deps);
    names={'libgmp.so.10','libmpfr.so.6'};
    if ismac, names={'libgmp.10.dylib','libmpfr.6.dylib'}; end
    for name=names
        provider=java.io.File(fullfile(folder,'libis-deps',name{1})).getCanonicalFile();
        assert(~provider.toPath().startsWith(base),'libis:providers','Install dependencies outside the source tree.');
        link=java.io.File(fullfile(deps,name{1})).toPath();
        java.nio.file.Files.createSymbolicLink(link,provider.toPath(),javaArray('java.nio.file.attribute.FileAttribute',0));
    end
end
libis_identity(fullfile(stage,relative,['multi_mex.' mexext]));
java.nio.file.Files.move(java.io.File(stage).toPath(),dest.toPath(),javaArray('java.nio.file.CopyOption',0));
fprintf('Installed local %s build in %s. Restart MATLAB before switching.\n',api,destination);
end

function copyChecked(root,stage,name)
% Reject a symbolic link at the source file and compare the copy with its original.
src=fullfile(root,name);
dst=fullfile(stage,name);
if ~isfolder(fileparts(dst)), mkdir(fileparts(dst)); end
assert(~java.nio.file.Files.isSymbolicLink(java.io.File(src).toPath()),'libis:link','Unexpected link: %s',src);
before=digest(src);
copyfile(src,dst);
assert(strcmp(before,digest(dst)),'libis:changed','Copy mismatch: %s',name);
end

function value=digest(file)
% Hash the raw file bytes for the copy comparison.
value=libis_sha256(libis_read_bytes(file,'libis:missingFile','Cannot read %s'));
end

function discard(stage)
% Remove the temporary tree if it still exists after the install attempt.
if isfolder(stage), rmdir(stage,'s'); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

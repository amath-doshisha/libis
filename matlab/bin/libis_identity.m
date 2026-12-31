function info=libis_identity(file,action)
% LIBIS_IDENTITY Bind a gateway to the class and running MATLAB release.
%   libis_identity(file) checks the build record or kit metadata.
%   Use record or record-local as a second argument to create a new record.
%   The local form includes provider hashes on non-Windows platforms.
base=fileparts(fileparts(mfilename('fullpath')));
root=fileparts(base);
classfile=fullfile(base,'@multi','multi.m');
stamp=fullfile(fileparts(file),'libis-build.json');
info=struct('release',['R' version('-release')],'extension',mexext, ...
    'gateway',hashfile(file),'classHash',hashfile(classfile));
manifestFile=fullfile(base,'runtime.sha256');
if nargin>1
    if isfile(manifestFile), info.runtimeHash=hashfile(manifestFile); end
    if strcmp(action,'record-local') && ~ispc
        info.providers=localproviders(file);
    end
    assert(ismember(string(action),["record","record-local"]) && ~isfile(stamp),'Refusing to replace a build record.');
    libis_write_record(stamp,info);
    return
end
if isfile(stamp)
    saved=jsondecode(fileread(stamp));
    if isfield(saved,'runtimeHash'), info.runtimeHash=hashfile(manifestFile); end
    if isfield(saved,'providers')
        info.providers=localproviders(file);
    end
    assert(isequal(saved,info),'libis:identity','Gateway, class or platform mismatch.');
else
    index=fullfile(root,'SHA256SUMS');
    meta=fullfile(root,'BUILD.json');
    assert(isfile(index) && isfile(meta),'libis:identity','Missing build identity. Use a matching kit or rebuild.');
    manifest=jsondecode(fileread(meta));
    sums=splitlines(string(fileread(index)));
    rel=strrep(file(numel(root)+2:end),filesep,'/');
    assert(strcmp(manifest.release,info.release) && strcmp(manifest.extension,mexext) ...
        && any(sums==string([info.classHash '  matlab/@multi/multi.m'])) ...
        && any(sums==string([info.gateway '  ' rel])), ...
        'libis:identity','Wrong kit or mixed class and gateway.');
end
end

function providers=localproviders(file)
% Hash the GMP and MPFR files selected through local libis-deps links.
folder=fullfile(fileparts(file),'libis-deps');
if ismac
    names={'libgmp.10.dylib','libmpfr.6.dylib'};
else
    names={'libgmp.so.10','libmpfr.so.6'};
end
providers=struct('gmp',hashfile(fullfile(folder,names{1})), ...
    'mpfr',hashfile(fullfile(folder,names{2})));
end

function value=hashfile(file)
% Hash the binary contents after checking the read count against the file size.
data=libis_read_bytes(file,'','Cannot read %s');
value=libis_sha256(data);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

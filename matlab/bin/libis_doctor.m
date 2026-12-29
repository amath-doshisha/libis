function deps=libis_doctor()
% LIBIS_DOCTOR Check the selected installation, calculations and actual providers.
libis_verify;
file=libis_check();
deps=multi_mex('libis_dependencies');
assert(isstruct(deps) && all(isfield(deps,{'gmp','mpfr','gmp_version','mpfr_version'})), ...
    'libis:providers','Use a current gateway with dependency reporting.');
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
local=startsWith(file,[fullfile(root,'build') filesep]);
for name={'gmp','mpfr'}
    key=name{1};
    provider=deps.(key);
    ver=deps.([key '_version']);
    assert(isfile(provider) && ~strcmp(provider,file) && ~isempty(ver), ...
        'libis:providers','Missing shared provider for %s',key);
    if local && ~ispc
        if strcmp(key,'gmp'), major='10'; else, major='6'; end
        if ismac, suffix=['.' major '.dylib']; else, suffix=['.so.' major]; end
        expected=fullfile(fileparts(file),'libis-deps',['lib' key suffix]);
        if isfolder(fileparts(expected))
            assert(isfile(expected) && strcmp(char(java.io.File(expected).getCanonicalPath()), ...
                char(java.io.File(provider).getCanonicalPath())), ...
                'libis:providers','Loaded %s differs from CMake selection. Restart MATLAB.',key);
        end
    end
    fprintf('%s %s %s\n',upper(key),ver,provider);
end
% Supplied kits carry a build record. Local builds have their own identity.
meta=fullfile(root,'BUILD.json');
evidence=fullfile(root,'matlab','ACCEPTANCE.json');
if isfile(meta) || (isfile(evidence) && startsWith(file,fullfile(root,'matlab','bin',filesep)))
    if isfile(meta)
        data=jsondecode(fileread(meta));
        rows=data.binaries;
        field='sha256';
    else
        data=jsondecode(fileread(evidence));
        rows=data.builds;
        field='gateway';
    end
    info=libis_identity(file);
    matches=false;
    for k=1:numel(rows)
        row=rows(k);
        if iscell(rows), row=rows{k}; end
        if strcmp(row.(field),info.gateway)
            assert(strcmp(row.GMP,deps.gmp_version) && strcmp(row.MPFR,deps.mpfr_version), ...
                'libis:providers','GMP or MPFR differs from the selected build.');
            matches=true;
        end
    end
    assert(matches,'libis:providers','No matching gateway in build evidence.');
    disp('PROVIDERS_OK')
end
fprintf('Scalar / matrix / interval PASS\nlibis doctor OK\n');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

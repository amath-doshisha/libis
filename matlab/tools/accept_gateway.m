function file=accept_gateway(stable,target,api,includes,mpfr,gmp)
% ACCEPT_GATEWAY Build and test one candidate after confirming the stable release.
% Use one new MATLAB session per target and API. Never replace a saved gateway.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'matlab','bin'));
% build_gateway enforces the stable release before creating output.
assert(isfile(fullfile(root,'lib','MASTER.json')),'Verify the matching C kit before building.');
paths=libis_gateway_paths(root,target,api);
variant=paths.variant;
api=paths.api;
evidence=paths.evidence;
fprintf('%s | %s | %s | %s | %s | %s\n',char(datetime('now')),version,computer('arch'),mexext,target,api);
started=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss Z'));
compiler=libis_compiler_id(mex.getCompilerConfigurations('C','Selected'));
file=build_gateway(target,api,includes,mpfr,gmp,stable);
addpath(fullfile(root,'matlab','bin'),fullfile(root,'test','matlab'),fullfile(root,'samples','matlab'))
assert(strcmp(file,paths.file) && isfile(paths.record),'libis:identity','Missing build record.');
% libis_setup checks this gateway before returning its path.
assert(strcmp(libis_setup(variant,api),file));
test_multi_gateway
basic
interval_basics
% Write evidence only after loading and all calculations have succeeded.
info=libis_identity(file);
manifest=jsondecode(fileread(fullfile(root,'cmake','distribution','selection.json')));
libis_compiler_id(mex.getCompilerConfigurations('C','Selected'),compiler);
info.source=manifest.source;
info.target=target;
info.api=api;
info.matlabVersion=version;
info.compiler=[compiler.name ' ' compiler.version];
info.started=started;
info.created=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss Z'));
libis_write_record(evidence,info);
fprintf('PASS %s\n',file);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

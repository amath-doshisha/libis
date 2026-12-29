function file=accept_gateway(stable,target,api,includes,mpfr,gmp)
% ACCEPT_GATEWAY Build and test one candidate after confirming the stable release.
% Use one new MATLAB session per target and API. Never replace a saved gateway.
release=['R' version('-release')];
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'matlab','bin'));
libis_stable(stable);
assert(isfile(fullfile(root,'lib','MASTER.json')),'Verify the matching C kit before building.');
name=strsplit(char(target),'/');
assert(numel(name)==3 && all(cellfun(@(s) ~isempty(regexp(s,'^[a-z0-9_-]+$','once')),name)));
variant=name{3};
if strcmp(name{2},'universal2'), variant='universal'; end
api=validatestring(api,{'R2017b','R2018a'});
output=fullfile(root,'matlab','bin',release,mexext,variant,api,['multi_mex.' mexext]);
assert(~isfile(output),'Use a fresh staging tree. Output exists: %s',output);
fprintf('%s | %s | %s | %s | %s | %s\n',char(datetime('now')),version,computer('arch'),mexext,target,api);
started=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss Z'));
file=build_gateway(target,api,includes,mpfr,gmp,stable);
addpath(fullfile(root,'matlab','bin'),fullfile(root,'test','matlab'),fullfile(root,'samples','matlab'))
if ~isfile(fullfile(fileparts(file),'libis-build.json')), libis_identity(file,'record'); end
assert(strcmp(libis_setup(variant,api),file));
libis_check
test_multi_gateway
basic
interval_basics
% Write evidence only after loading and all calculations have succeeded.
info=libis_identity(file);
manifest=jsondecode(fileread(fullfile(root,'cmake','distribution','selection.json')));
compiler=mex.getCompilerConfigurations('C','Selected');
assert(~isempty(compiler),'Missing selected MATLAB C compiler');
info.source=manifest.source;
info.target=target;
info.api=api;
info.matlabVersion=version;
info.compiler=[compiler.Name ' ' compiler.Version];
info.started=started;
info.created=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss Z'));
fid=fopen(fullfile(fileparts(file),'acceptance.json'),'wt');
assert(fid>=0,'Cannot write acceptance evidence.');
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(info));
fprintf('PASS %s\n',file);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

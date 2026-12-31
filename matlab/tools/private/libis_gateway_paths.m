function p=libis_gateway_paths(root,target,api)
% LIBIS_GATEWAY_PATHS Resolve a listed archive and require a fresh output set.
%   No directories are created. The build checks host compatibility separately.
p.api=validatestring(api,{'R2017b','R2018a'});
targets=splitlines(string(fileread(fullfile(root,'cmake','distribution','targets.txt'))));
assert((isstring(target) && isscalar(target)) || (ischar(target) && isrow(target)), ...
    'libis:target','Expected one archive target.');
parts=strsplit(char(target),'/');
assert(numel(parts)==3 && any(strcmp(target,targets)),'libis:target','Unknown libis target.');
p.platform=parts{1};
p.variant=parts{3};
if strcmp(parts{2},'universal2'), p.variant='universal'; end
archive='libis.a';
if ismember(string(p.variant),["msvc","clang-cl"]), archive='libis.lib'; end
p.archive=fullfile(root,'lib',parts{:},archive);
folder=fullfile(root,'matlab','bin',['R' version('-release')],mexext,p.variant,p.api);
p.file=fullfile(folder,['multi_mex.' mexext]);
p.record=fullfile(folder,'libis-build.json');
p.evidence=fullfile(folder,'acceptance.json');
for path={p.file,p.record,p.evidence}
    assert(~isfile(path{1}) && ~isfolder(path{1}),'libis:exists', ...
        'Use a fresh staging tree. Output exists: %s',path{1});
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

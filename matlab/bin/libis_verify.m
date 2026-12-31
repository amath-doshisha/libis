function libis_verify()
% LIBIS_VERIFY Verify listed files and required entries in a runtime tree or extracted kit.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
manifest=fullfile(root,'matlab','runtime.sha256');
source=isfile(manifest);
if ~source, manifest=fullfile(root,'SHA256SUMS'); end
assert(isfile(manifest),'libis:manifest','Missing runtime checksum list: %s',manifest);
receipt=fullfile(root,'DELIVERY.json');
if source && isfile(receipt)
    record=jsondecode(fileread(receipt));
    key=matlab.lang.makeValidName('matlab/runtime.sha256');
    assert(isfield(record.files,key) && strcmp(record.files.(key),checksum(manifest,false)), ...
        'libis:manifest','Runtime list differs from DELIVERY.json. Restore the original download.');
end
lines=splitlines(string(fileread(manifest)));
names=strings(size(lines));
count=0;
for i=1:numel(lines)
    line=char(lines(i));
    if isempty(line), continue; end
    assert(~isempty(regexp(line,'^[0-9a-f]{64}  [a-zA-Z0-9_@.-]+(/[a-zA-Z0-9_@.-]+)*$','once')), ...
        'libis:manifest','Invalid checksum entry in %s at line %d.',manifest,i);
    name=line(67:end);
    assert(~any(ismember(split(string(name),'/'),[".",".."])),'libis:manifest','Invalid path in %s at line %d: %s',manifest,i,name);
    names(i)=string(name);
    count=count+1;
end
entries=lines(names~="");
names=names(names~="");
if count>0
    [uniqueNames,~,idx]=unique(names);
    duplicates=uniqueNames(accumarray(idx(:),1)>1);
    if ~isempty(duplicates)
        error('libis:duplicateChecksum','Duplicate checksum entries in %s:\n%s', ...
            manifest,strjoin(duplicates,newline));
    end
end
for i=1:count
    name=char(names(i));
    file=fullfile(root,name);
    assert(isfile(file),'libis:missingFile', ...
        'Required file not found: %s. Restore the original file.',name);
    line=char(entries(i));
    assert(strcmp(checksum(file,source),line(1:64)),'libis:changed', ...
        'Checksum mismatch: %s. Restore the original file.',name);
end
required=["matlab/@multi/multi.m","matlab/bin/libis_setup.m","matlab/bin/libis_verify.m"];
if ~source
    required=[required,"BUILD.json","README.md","README.ja.md","LICENSE", ...
        "matlab/README.md","matlab/README.ja.md","matlab/DISTRIBUTION.md","matlab/DISTRIBUTION.ja.md"];
    meta=jsondecode(fileread(fullfile(root,'BUILD.json')));
    for k=1:numel(meta.binaries)
        row=meta.binaries(k);
        if iscell(row), row=row{1}; end
        required(end+1)=string(row.file);
    end
end
% Keep the shipped examples required even when the manifest omits one.
samples = ["basic","cancellation","interval_basics","linear_system", ...
    "machine_epsilon","matrix_conversion","plot_eigenvalues","prescribed_spectrum","sample_bidiag_lower","sample_bidiag_upper","sample_matTN"];
required=[required,"samples/matlab/"+samples+".m"];
for folder=["matlab/@multi","matlab/bin","test/matlab"]
    files=dir(fullfile(root,folder,'*.m'));
    required=[required,folder+"/"+string({files.name})];
end
unregistered=setdiff(required,names);
if ~isempty(unregistered)
    error('libis:unregisteredFile', ...
        'Files missing from the checksum list in %s:\n%s\nRestore the original list or move extra files outside libis.', ...
        manifest,strjoin(unregistered,newline));
end
checkSamples(root,names);
fprintf('Verified %d files\n',count);
end

function checkSamples(root,names)
% Reject reserved or conflicting extra sample names and warn about other extras.
folder=fullfile(root,'samples','matlab');
files=dir(fullfile(folder,'*.m'));
extra=setdiff("samples/matlab/"+string({files.name}),names);
if isempty(extra), return; end
[~,protected]=fileparts(names);
protected=[protected(:); "multi_mex"; "make"];
for file=extra(:).'
    [~,name]=fileparts(file);
    if any(strcmpi(name,["startup","finish","pathdef"]))
        error('libis:startupFile', ...
            'Reserved MATLAB file: %s. Move it outside samples/matlab. For startup.m, check userpath.',file);
    end
    % Ignore the extra file itself if samples is already on the path.
    hits=string(which(char(name),'-all'));
    if any(strcmpi(name,protected)) || any(~strcmp(hits,fullfile(root,file)))
        error('libis:nameConflict','Name conflict: %s. Rename the file or move it outside samples/matlab.',file);
    end
    warning('libis:extraSample','Additional sample file (not verified): %s',file);
end
end

function value=checksum(path,normalize)
% Hash bytes, converting CRLF to LF only when normalize is true.
bytes=libis_read_bytes(path,'libis:missing','Cannot open file for reading: %s');
if normalize
    bytes=uint8(strrep(char(bytes.'),sprintf('\r\n'),sprintf('\n')));
end
value=libis_sha256(bytes);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

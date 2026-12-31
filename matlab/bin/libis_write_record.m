function libis_write_record(file,info)
% LIBIS_WRITE_RECORD  Publish a verified UTF-8 JSON record without replacement.
%   libis_write_record(file,info) stages bytes in the same filesystem.
%   On failure the caller's existing file is left untouched.
assert(~isfile(file) && ~isfolder(file),'libis:exists','Record exists: %s',file);
folder=fileparts(file);
if isempty(folder), folder=pwd; end
work=tempname(folder);
[ok,msg,id]=mkdir(work);
assert(ok && isempty(id),'libis:record','Cannot create staging directory: %s',msg);
remove=onCleanup(@() rmdir(work,'s'));
tmp=fullfile(work,'record.json');
bytes=unicode2native([jsonencode(info) newline],'UTF-8');
fid=fopen(tmp,'wb');
assert(fid>=0,'libis:record','Cannot open temporary record for %s',file);
try
    count=fwrite(fid,bytes,'uint8');
    [~,err]=ferror(fid);
catch failure
    fclose(fid);
    rethrow(failure)
end
status=fclose(fid);
assert(count==numel(bytes) && err==0 && status==0,'libis:record','Incomplete record for %s',file);
saved=libis_read_bytes(tmp,'libis:record','Cannot read back %s');
assert(isequal(saved(:),bytes(:)),'libis:record','Record verification failed: %s',file);
libis_publish_file(tmp,file);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

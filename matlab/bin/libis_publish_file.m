function libis_publish_file(source,destination)
% LIBIS_PUBLISH_FILE Publish one staged file without replacing another file.
%   libis_publish_file(source,destination) requires the same filesystem.
%   Windows moves source. Other platforms hard-link it and the caller
%   retains source until its temporary workspace is cleaned up.
if ispc
    System.IO.File.Move(source,destination);
else
    java.nio.file.Files.createLink(java.io.File(destination).toPath(),java.io.File(source).toPath());
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

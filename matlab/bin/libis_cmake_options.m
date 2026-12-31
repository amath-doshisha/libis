function extra=libis_cmake_options(options)
% LIBIS_CMAKE_OPTIONS  Format supported CMake options from a scalar struct.
assert(isstruct(options) && isscalar(options),'Provide a scalar options struct.');
extra='';
for entry=fieldnames(options).'
    key=entry{1};
    value=char(options.(key));
    assert(isrow(value) && ~isempty(regexp(value,'^[A-Za-z0-9ぁ-ゖァ-ヺー一-龯々 _./:+()\\-]+$','once')),'Invalid option value.');
    switch key
        case 'Generator'
            extra=[extra ' -G "' value '"'];
            % Visual Studio otherwise defaults to ARM64 on Windows on Arm.
            if ispc && strcmp(mexext,'mexw64') && startsWith(value,'Visual Studio ')
                extra=[extra ' -A x64'];
            end
        case {'GMP_ROOT','MPFR_ROOT','CMAKE_C_COMPILER','CMAKE_TOOLCHAIN_FILE','VCPKG_TARGET_TRIPLET'}
            extra=[extra ' "-D' key '=' value '"'];
        otherwise
            error('libis:option','Unknown option %s',key);
    end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT

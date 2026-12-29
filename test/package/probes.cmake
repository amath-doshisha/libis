# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# vcpkg forwards paths through CMake code. Normalize Windows separators first.
file(TO_CMAKE_PATH "${LIBIS_API_PROBE}" _libis_probe_source)
add_executable(installed_api "${_libis_probe_source}")
target_link_libraries(installed_api PRIVATE libis::libis)
add_test(NAME installed_api COMMAND installed_api)
add_executable(installed_compat "${CMAKE_CURRENT_LIST_DIR}/../api/compat.c")
target_link_libraries(installed_compat PRIVATE libis::libis)
add_test(NAME installed_compat COMMAND installed_compat)
if(EXISTS "${LIBIS_PC_DIR}/libis.pc")
  include("${CMAKE_CURRENT_LIST_DIR}/pkgconfig.cmake")
endif()

# These are ordinary user-mode consumers of an already installed library.
# CLANG64 does not add the execution-level manifest that MSVC supplies.
if(MINGW AND CMAKE_C_COMPILER_ID STREQUAL "Clang")
  enable_language(RC)
  foreach(probe IN ITEMS installed_api installed_compat installed_pkgconfig)
    if(TARGET ${probe})
      target_sources(${probe} PRIVATE "${CMAKE_CURRENT_LIST_DIR}/consumer.rc")
    endif()
  endforeach()
endif()

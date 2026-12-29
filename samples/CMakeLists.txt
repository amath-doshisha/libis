# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
cmake_minimum_required(VERSION 3.18)
project(libis_examples LANGUAGES C)
find_package(libis CONFIG REQUIRED)
enable_testing()
# The public headers and examples contain UTF-8 comments.
if(MSVC)
  add_compile_options(/utf-8)
endif()
include(examples.cmake)
foreach(example IN LISTS LIBIS_C_EXAMPLES)
  add_executable(${example} c/${example}.c)
  target_link_libraries(${example} PRIVATE libis::libis)
  add_test(NAME ${example} COMMAND ${example})
  set_tests_properties(${example} PROPERTIES TIMEOUT 15 LABELS "samples;numerical")
endforeach()
# Development probes are optional. Installed examples need only libis.
if(DEFINED LIBIS_API_PROBE)
  if(NOT DEFINED LIBIS_PROBE_DIR)
    set(LIBIS_PROBE_DIR "${CMAKE_CURRENT_LIST_DIR}/../test/package")
  endif()
  include("${LIBIS_PROBE_DIR}/probes.cmake")
endif()

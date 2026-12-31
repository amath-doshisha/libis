# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
cmake_minimum_required(VERSION 3.18)
project(libis LANGUAGES C)
include(GNUInstallDirs)
include(cmake/Files.cmake)
option(LIBIS_BUILD_MEX "Build MATLAB gateway" OFF)
include(cmake/Dependencies.cmake)

add_library(libis ${LIBIS_SOURCES} ${LIBIS_HEADERS})
add_library(libis::libis ALIAS libis)
set_target_properties(libis PROPERTIES PREFIX "")
if(WIN32 AND BUILD_SHARED_LIBS)
  # Export only the supported C API, excluding internal data and CRT symbols.
  set(symbols_file "${CMAKE_CURRENT_SOURCE_DIR}/cmake/public-symbols.txt")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${symbols_file}")
  file(READ "${symbols_file}" exports)
  file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/libis.def"
    CONTENT "EXPORTS\n@exports@\n" @ONLY)
  target_sources(libis PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/libis.def")
endif()
target_compile_features(libis PUBLIC c_std_11)
target_include_directories(libis PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src" PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")
target_link_libraries(libis PUBLIC libis::MPFR libis::GMP)
if(UNIX)
  target_link_libraries(libis PUBLIC m)
endif()
if(MSVC)
  target_include_directories(libis PRIVATE cmake/msvc)
  target_compile_definitions(libis PRIVATE _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
  target_compile_options(libis PRIVATE /utf-8)
elseif(CMAKE_C_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
  target_compile_options(libis PRIVATE -Wall -Wextra -Wcast-align "$<$<CONFIG:Release>:-funroll-loops>")
endif()

# GCC 13.3 can crash in cunroll in libis_zsolve_gauss_lu at -O3 on Linux x86-64.
# Keep the workaround local to this translation unit and Release builds.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$"
   AND CMAKE_C_COMPILER_ID STREQUAL "GNU" AND CMAKE_C_COMPILER_VERSION MATCHES "^13[.]3([.]|$)")
  set_property(SOURCE src/solve/zsolve.c APPEND PROPERTY COMPILE_OPTIONS "$<$<CONFIG:Release>:-O2>")
endif()

# Keep the original attribution and redistribution text with binary installs.
set(notices "")
foreach(origin IN ITEMS src/mt19937ar.c src/GeneralHashFunctions.h)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${origin}")
  file(READ "${origin}" source_text)
  string(FIND "${source_text}" "*/" end_comment)
  if(end_comment LESS 1 OR NOT source_text MATCHES "^/[*]")
    message(FATAL_ERROR "Check notice in ${origin}")
  endif()
  math(EXPR length "${end_comment} + 2")
  string(SUBSTRING "${source_text}" 0 ${length} notice)
  string(APPEND notices "${origin}\n${notice}\n\n")
endforeach()
string(APPEND notices "GMP and GNU MPFR: GNU LGPL version 3. See licenses/README.md, "
  "licenses/LGPL-3.0.txt and licenses/GPL-3.0.txt.\n")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt" "${notices}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS cmake/legal.sha256)
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/cmake/legal.sha256" legal_manifest)
string(SHA256 legal_digest "${legal_manifest}")
configure_file(cmake/CheckLegal.cmake.in CheckLegal.cmake @ONLY)
include("${CMAKE_CURRENT_BINARY_DIR}/CheckLegal.cmake")
install(SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/CheckLegal.cmake")
install(TARGETS libis EXPORT libisTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES cmake/licenses/MT19937.txt cmake/licenses/GeneralHashFunctions.txt
  cmake/licenses/GPL-3.0.txt cmake/licenses/LGPL-3.0.txt cmake/licenses/README.md cmake/licenses/README.ja.md
  DESTINATION "${CMAKE_INSTALL_DATADIR}/doc/libis/licenses")
install(FILES LICENSE NOTICE.md NOTICE.ja.md THIRD-PARTY.md THIRD-PARTY.ja.md "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt"
  DESTINATION "${CMAKE_INSTALL_DATADIR}/doc/libis")
install(FILES ${LIBIS_HEADERS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/libis")
install(EXPORT libisTargets NAMESPACE libis:: DESTINATION ${config_dir})
install(FILES cmake/libisConfig.cmake cmake/Dependencies.cmake DESTINATION ${config_dir})

set(sample_dir "${CMAKE_INSTALL_DATADIR}/libis/samples")
include(samples/examples.cmake)
install(FILES samples/CMakeLists.txt samples/examples.cmake samples/README.md samples/README.ja.md DESTINATION "${sample_dir}")
foreach(example IN LISTS LIBIS_C_EXAMPLES)
  install(FILES "samples/c/${example}.c" DESTINATION "${sample_dir}/c")
endforeach()

include(CTest)
if(BUILD_TESTING)
  include(cmake/Tests.cmake)
endif()

option(LIBIS_BUILD_PROGRAMS "Build command-line tools" OFF)
if(LIBIS_BUILD_PROGRAMS)
  add_custom_target(libis_programs)
  set(libis_program_sources
    prog/generate/matgen.c
    prog/generate/matgen_dhToda.c
    prog/display/matshow.c
    prog/display/matshow2.c
    prog/display/imatshow2.c
    prog/transform/mattrans.c
    prog/eigen/mateig.c
    prog/eigen/mateig_krawczyk.c
    prog/eigen/eig_dqds.c
    prog/eigen/dqds_rmulti.c
    prog/nonlinear/solve_newton.c)
  foreach(source IN LISTS libis_program_sources)
    get_filename_component(tool "${source}" NAME_WE)
    add_executable(${tool} "${source}")
    target_link_libraries(${tool} PRIVATE libis)
    add_dependencies(libis_programs ${tool})
    if(MSVC)
      target_compile_options(${tool} PRIVATE /utf-8)
      target_compile_definitions(${tool} PRIVATE _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
    endif()
  endforeach()
endif()

if(LIBIS_BUILD_MEX)
  set(LIBIS_MEX_API R2018a CACHE STRING "MATLAB complex API")
  if(NOT LIBIS_MEX_API MATCHES "^(R2017b|R2018a)$")
    message(FATAL_ERROR "Expected R2017b or R2018a")
  endif()
  if(BUILD_TESTING)
    find_package(Matlab REQUIRED COMPONENTS MAIN_PROGRAM)
  else()
    find_package(Matlab REQUIRED)
  endif()
  set_property(TARGET libis PROPERTY POSITION_INDEPENDENT_CODE ON)
  # Only the C entry points are present. Do not export C++ adapters on macOS.
  if(APPLE)
    set(Matlab_HAS_CPP_API FALSE)
  endif()
  matlab_add_mex(NAME multi_mex SRC matlab/multi_mex.c LINK_TO libis ${LIBIS_MEX_API})
  file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/libis-mex-compiler.txt"
    "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}")
  set(multi_dir "${CMAKE_INSTALL_LIBDIR}/libis/matlab")
  if(APPLE)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    target_link_options(multi_mex PRIVATE "LINKER:-headerpad_max_install_names")
    set(mex_check "${CMAKE_CURRENT_SOURCE_DIR}/matlab/tools/macos_links.py")
    set_property(TARGET multi_mex APPEND PROPERTY LINK_DEPENDS "${mex_check}")
    add_custom_command(TARGET multi_mex POST_BUILD
      COMMAND "${Python3_EXECUTABLE}" -B "${mex_check}" --fix "$<TARGET_FILE:multi_mex>" VERBATIM)
    if(BUILD_TESTING)
      add_test(NAME matlab_macos_links COMMAND "${Python3_EXECUTABLE}" -B
        "${mex_check}" "$<TARGET_FILE:multi_mex>")
    endif()
    set_target_properties(multi_mex PROPERTIES BUILD_WITH_INSTALL_RPATH TRUE
      INSTALL_RPATH "@loader_path;@loader_path/../..")
  elseif(WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    if(NOT WIN32)
      target_link_libraries(multi_mex ${CMAKE_DL_LIBS})
      set_target_properties(multi_mex PROPERTIES BUILD_WITH_INSTALL_RPATH TRUE
        INSTALL_RPATH "$ORIGIN/libis-deps;$ORIGIN;$ORIGIN/../..")
    endif()
    set(mex_check "${CMAKE_CURRENT_SOURCE_DIR}/matlab/tools/native_links.py")
    set_property(TARGET multi_mex APPEND PROPERTY LINK_DEPENDS "${mex_check}")
    add_custom_command(TARGET multi_mex POST_BUILD
      COMMAND "${Python3_EXECUTABLE}" -B "${mex_check}" "$<TARGET_FILE:multi_mex>" VERBATIM)
  elseif(UNIX)
    set_target_properties(multi_mex PROPERTIES INSTALL_RPATH "$ORIGIN/../..")
  endif()
  install(TARGETS multi_mex LIBRARY DESTINATION "${multi_dir}" RUNTIME DESTINATION "${multi_dir}")
  include(cmake/MatlabRuntime.cmake)
  if(BUILD_TESTING)
    add_test(NAME matlab_gateway COMMAND "${Matlab_MAIN_PROGRAM}" -batch
      "addpath('matlab','test/matlab'); addpath('$<TARGET_FILE_DIR:multi_mex>'); test_multi_gateway")
    set_tests_properties(matlab_gateway PROPERTIES LABELS "matlab;integration"
      WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" TIMEOUT 240 RUN_SERIAL TRUE)
    if(NOT IS_ABSOLUTE "${multi_dir}" AND NOT IS_ABSOLUTE "${sample_dir}"
        AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_BINDIR}" AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
      configure_file(test/package/stage_matlab.cmake.in stage-matlab.cmake @ONLY)
      add_test(NAME matlab_layout COMMAND "${CMAKE_COMMAND}" "-Dconfig=$<CONFIG>"
        -P "${CMAKE_CURRENT_BINARY_DIR}/stage-matlab.cmake")
      set_tests_properties(matlab_layout PROPERTIES LABELS "matlab;package"
        FIXTURES_SETUP installed_matlab TIMEOUT 60 RUN_SERIAL TRUE)
      configure_file(test/package/matlab.cmake.in matlab-sample.cmake @ONLY)
      add_test(NAME matlab_installed COMMAND "${CMAKE_COMMAND}" "-Dconfig=$<CONFIG>"
        -P "${CMAKE_CURRENT_BINARY_DIR}/matlab-sample.cmake")
      set_tests_properties(matlab_installed PROPERTIES LABELS "matlab;samples;package"
        FIXTURES_REQUIRED installed_matlab TIMEOUT 240 RUN_SERIAL TRUE)
    endif()
  endif()
  if(MSVC)
    # Avoid changing the recorded gateway hash just because the link time changed.
    if(CMAKE_C_COMPILER_ID STREQUAL "MSVC" AND MSVC_VERSION GREATER_EQUAL 1930)
      target_link_options(multi_mex PRIVATE /Brepro)
    endif()
    target_compile_options(multi_mex PRIVATE /utf-8)
    target_compile_definitions(multi_mex PRIVATE _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
  endif()
endif()

if(BUILD_TESTING AND LIBIS_BUILD_PROGRAMS)
  get_property(targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
  foreach(tool IN LISTS targets)
    get_target_property(files ${tool} SOURCES)
    if(files MATCHES "^prog/.*[.]c$")
      add_test(NAME cli_${tool} COMMAND ${CMAKE_COMMAND}
        "-DBIN=$<TARGET_FILE_DIR:${tool}>" "-DSUFFIX=${CMAKE_EXECUTABLE_SUFFIX}"
        "-DTOOL=${tool}" -P "${CMAKE_CURRENT_SOURCE_DIR}/test/integration/cli.cmake")
      set_tests_properties(cli_${tool} PROPERTIES LABELS cli TIMEOUT 30)
    endif()
  endforeach()
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/cli-test")
  if(Python3_Interpreter_FOUND)
    add_test(NAME cli_numeric COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/test/integration/cli_numeric.py"
      "$<TARGET_FILE_DIR:matgen>" "${CMAKE_EXECUTABLE_SUFFIX}")
    set_tests_properties(cli_numeric PROPERTIES LABELS "cli;numerical" TIMEOUT 120)
  endif()
  add_test(NAME cli_roundtrip COMMAND ${CMAKE_COMMAND}
    "-DBIN=$<TARGET_FILE_DIR:matgen>" "-DSUFFIX=${CMAKE_EXECUTABLE_SUFFIX}"
    -DTOOL=roundtrip -P "${CMAKE_CURRENT_SOURCE_DIR}/test/integration/cli.cmake")
  set_tests_properties(cli_roundtrip PROPERTIES LABELS cli TIMEOUT 120 WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/cli-test")
endif()

if(UNIX OR MINGW)
  file(RELATIVE_PATH pc_prefix "${CMAKE_INSTALL_FULL_LIBDIR}/pkgconfig" "${CMAKE_INSTALL_PREFIX}")
  foreach(dir IN ITEMS LIBDIR INCLUDEDIR)
    if(IS_ABSOLUTE "${CMAKE_INSTALL_${dir}}")
      set(pc_${dir} "${CMAKE_INSTALL_${dir}}")
    else()
      set(pc_${dir} "\${prefix}/${CMAKE_INSTALL_${dir}}")
    endif()
  endforeach()
  configure_file(cmake/libis.pc.in libis.pc @ONLY)
  install(FILES "${CMAKE_CURRENT_BINARY_DIR}/libis.pc" DESTINATION "${CMAKE_INSTALL_LIBDIR}/pkgconfig")
endif()

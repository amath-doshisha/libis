# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
set(LIBIS_DEPENDENCY_LINKAGE AUTO CACHE STRING "GMP and MPFR linkage (independent of BUILD_SHARED_LIBS)")
set_property(CACHE LIBIS_DEPENDENCY_LINKAGE PROPERTY STRINGS AUTO SHARED STATIC)
if(NOT LIBIS_DEPENDENCY_LINKAGE MATCHES "^(AUTO|SHARED|STATIC)$")
  message(FATAL_ERROR "LIBIS_DEPENDENCY_LINKAGE must be AUTO, SHARED or STATIC")
endif()

if(LIBIS_BUILD_MEX)
  if(LIBIS_DEPENDENCY_LINKAGE STREQUAL "STATIC")
    message(FATAL_ERROR "MEX requires shared GMP and MPFR")
  endif()
  set(LIBIS_DEPENDENCY_LINKAGE SHARED)
endif()

function(libis_link_kind path result)
  get_filename_component(real "${path}" REALPATH)
  file(READ "${real}" magic LIMIT 8 HEX)
  set(kind UNKNOWN)
  if(WIN32 AND magic STREQUAL "213c617263683e0a")
    # Both COFF import libraries and static archives can end in .lib.
    find_program(LIBIS_SYMBOL_TOOL NAMES llvm-nm dumpbin nm)
    if(LIBIS_SYMBOL_TOOL)
      if(LIBIS_SYMBOL_TOOL MATCHES "dumpbin")
        set(flags /NOLOGO /LINKERMEMBER:1)
      else()
        set(flags --defined-only --extern-only)
      endif()
      execute_process(COMMAND "${LIBIS_SYMBOL_TOOL}" ${flags} "${real}"
        OUTPUT_VARIABLE symbols RESULT_VARIABLE status ERROR_QUIET)
      if(status EQUAL 0)
        if(symbols MATCHES "(__imp_+|__IMPORT_DESCRIPTOR_)(lib)?(gmp|mpfr)")
          set(kind SHARED)
        elseif(symbols MATCHES "(__gmp[zqfn]?_|mpfr_)")
          set(kind STATIC)
        endif()
      endif()
    endif()
  elseif(APPLE)
    # Universal containers can hold either archives or dylibs.
    execute_process(COMMAND /usr/bin/otool -arch all -hv "${real}"
      OUTPUT_VARIABLE headers RESULT_VARIABLE status ERROR_QUIET)
    if(status EQUAL 0 AND headers MATCHES "DYLIB" AND NOT headers MATCHES "OBJECT")
      set(kind SHARED)
    elseif(status EQUAL 0 AND headers MATCHES "OBJECT" AND NOT headers MATCHES "DYLIB")
      set(kind STATIC)
    endif()
  elseif(magic STREQUAL "213c617263683e0a")
    set(kind STATIC)
  elseif(magic MATCHES "^7f454c46")
    file(READ "${real}" elf_type OFFSET 16 LIMIT 2 HEX)
    if(elf_type MATCHES "^(0300|0003)$")
      set(kind SHARED)
    endif()
  endif()
  set(${result} "${kind}" PARENT_SCOPE)
endfunction()

# Resolve headers and libraries again on each consuming machine.
function(libis_dependency name)
  if(TARGET libis::${name})
    return()
  endif()
  string(TOLOWER "${name}" lower)
  set(prefix "${${name}_ROOT}")
  if(NOT prefix)
    set(prefix "$ENV{${name}_ROOT}")
  endif()
  # A changed root must not silently reuse another installation.
  if(DEFINED LIBIS_LAST_${name}_ROOT AND NOT "${LIBIS_LAST_${name}_ROOT}" STREQUAL "${prefix}")
    foreach(field IN ITEMS INCLUDE_DIR LIBRARY)
      if("${${name}_${field}}" STREQUAL "${LIBIS_LAST_${name}_${field}}")
        unset(${name}_${field} CACHE)
      endif()
    endforeach()
  endif()
  if(DEFINED LIBIS_LAST_${name}_MODE AND
     NOT LIBIS_LAST_${name}_MODE STREQUAL LIBIS_DEPENDENCY_LINKAGE AND
     "${${name}_LIBRARY}" STREQUAL "${LIBIS_LAST_${name}_LIBRARY}" AND
     LIBIS_LAST_${name}_AUTO)
    unset(${name}_LIBRARY CACHE)
  endif()
  if(prefix)
    set(search PATHS "${prefix}" NO_DEFAULT_PATH)
  else()
    if(NOT CMAKE_CROSSCOMPILING)
      find_package(PkgConfig QUIET)
      if(PkgConfig_FOUND)
        pkg_check_modules(PC_${name} QUIET ${lower})
      endif()
    endif()
    set(search HINTS ${PC_${name}_PREFIX})
  endif()
  find_path(${name}_INCLUDE_DIR NAMES ${lower}.h ${search} PATH_SUFFIXES include REQUIRED)
  set(auto FALSE)
  if(NOT ${name}_LIBRARY OR (LIBIS_LAST_${name}_AUTO AND
     "${${name}_LIBRARY}" STREQUAL "${LIBIS_LAST_${name}_LIBRARY}"))
    set(auto TRUE)
  endif()
  if(WIN32)
    set(shared .dll.a .lib)
    set(static .a .lib)
  else()
    set(shared "${CMAKE_SHARED_LIBRARY_SUFFIX}")
    set(static "${CMAKE_STATIC_LIBRARY_SUFFIX}")
  endif()
  if(LIBIS_DEPENDENCY_LINKAGE STREQUAL "AUTO")
    set(CMAKE_FIND_LIBRARY_SUFFIXES ${shared} ${static})
  elseif(LIBIS_DEPENDENCY_LINKAGE STREQUAL "SHARED")
    set(CMAKE_FIND_LIBRARY_SUFFIXES ${shared})
  else()
    set(CMAKE_FIND_LIBRARY_SUFFIXES ${static})
  endif()
  find_library(${name}_LIBRARY NAMES ${lower} lib${lower} ${search} PATH_SUFFIXES lib lib64 REQUIRED)
  libis_link_kind("${${name}_LIBRARY}" kind)
  if(NOT LIBIS_DEPENDENCY_LINKAGE STREQUAL "AUTO" AND NOT kind STREQUAL LIBIS_DEPENDENCY_LINKAGE)
    message(FATAL_ERROR "${name}: expected ${LIBIS_DEPENDENCY_LINKAGE}, found ${kind}: ${${name}_LIBRARY}")
  endif()
  set(LIBIS_LAST_${name}_MODE "${LIBIS_DEPENDENCY_LINKAGE}" CACHE INTERNAL "Last linkage request")
  set(LIBIS_LAST_${name}_AUTO "${auto}" CACHE INTERNAL "Automatically selected library")
  set(${name}_LINK_KIND "${kind}" PARENT_SCOPE)
  set(LIBIS_LAST_${name}_ROOT "${prefix}" CACHE INTERNAL "Last dependency root")
  foreach(field IN ITEMS INCLUDE_DIR LIBRARY)
    set(LIBIS_LAST_${name}_${field} "${${name}_${field}}" CACHE INTERNAL "Last dependency path")
  endforeach()
  message(STATUS "${name} (${kind}): ${${name}_INCLUDE_DIR} / ${${name}_LIBRARY}")
  add_library(libis::${name} UNKNOWN IMPORTED)
  # Apple Clang can search /usr/local/include before explicit -isystem paths.
  if(APPLE)
    set_target_properties(libis::${name} PROPERTIES IMPORTED_NO_SYSTEM TRUE SYSTEM FALSE)
  endif()
  set_target_properties(libis::${name} PROPERTIES
    IMPORTED_LOCATION "${${name}_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${${name}_INCLUDE_DIR}")
endfunction()
libis_dependency(MPFR)
libis_dependency(GMP)

# Some Darwin GMP builds use Apple's reserved x18 as a limb loop counter.
# Check the actual arm64 code, since a patched build can have the same version.
if(APPLE AND ("arm64" IN_LIST CMAKE_OSX_ARCHITECTURES OR
   (NOT CMAKE_OSX_ARCHITECTURES AND CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64")))
  function(libis_check_darwin_gmp library)
    if(NOT EXISTS "${library}")
      return()
    endif()
    execute_process(
      COMMAND /usr/bin/otool -arch arm64 -tvV "${library}"
      COMMAND /usr/bin/awk [=[
        /^___gmpn_(sub_n|rshift):$/ { check=1; next }
        /^[^[:space:]]+:$/ { check=0 }
        check && /[[:space:]]lsr[[:space:]]+x18,/ { bad=1 }
        END { if (bad) print "reserved" }
      ]=]
      OUTPUT_VARIABLE result ERROR_QUIET)
    if(result MATCHES "reserved")
      message(FATAL_ERROR
        "Unsafe arm64 GMP uses reserved x18: ${library}. "
        "Use a Darwin-compatible GMP (e.g. 6.3.0) and matching MPFR. "
        "Set GMP_ROOT and MPFR_ROOT to their installation prefixes.")
    endif()
  endfunction()
  libis_check_darwin_gmp("${GMP_LIBRARY}")
  if(MPFR_LIBRARY MATCHES "[.]dylib$")
    execute_process(COMMAND /usr/bin/otool -arch arm64 -L "${MPFR_LIBRARY}"
      OUTPUT_VARIABLE linked ERROR_QUIET)
    string(REGEX MATCHALL "/[^\n\t]+/libgmp[.0-9]*[.]dylib" linked_gmp "${linked}")
    foreach(path IN LISTS linked_gmp)
      libis_check_darwin_gmp("${path}")
    endforeach()
  endif()
endif()

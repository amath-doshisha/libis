# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
function(libis_test_driver name source)
  add_executable(${name} ${source})
  target_link_libraries(${name} PRIVATE libis)
  if(MSVC)
    target_compile_options(${name} PRIVATE /utf-8)
    target_compile_definitions(${name} PRIVATE _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
  endif()
endfunction()

set(programs HashTest test_array test_bigint test_cnewton test_csolve
  test_deig test_dsolve test_func test_fvec test_gb test_mat test_mat3
  test_reig test_rmulti test_rsolve test_strings test_zeig test_zsolve)
foreach(name IN LISTS programs)
  libis_test_driver(${name} test/regression/${name}.c)
  # Check the two diagnostic cases with explicit status and output checks below.
  if(name STREQUAL "test_array" OR name STREQUAL "test_cnewton")
    continue()
  endif()
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES TIMEOUT 30 FAIL_REGULAR_EXPRESSION "Failed to compute|failed[.]")
endforeach()
foreach(name IN ITEMS test_deig test_reig test_zeig test_rsolve test_csolve)
  foreach(mode IN ITEMS t3 t4)
    add_test(NAME ${name}_${mode} COMMAND ${name} -${mode} -n 6)
    set_tests_properties(${name}_${mode} PROPERTIES TIMEOUT 30 FAIL_REGULAR_EXPRESSION "Failed to compute")
  endforeach()
endforeach()
foreach(name IN ITEMS test_rsolve test_csolve)
  add_test(NAME ${name}_c COMMAND ${name} -c -n 6)
endforeach()
get_property(regressions DIRECTORY PROPERTY TESTS)
set_tests_properties(${regressions} PROPERTIES LABELS regression TIMEOUT 30)
add_test(NAME array_scalar COMMAND test_array -y-ndim 1)
add_test(NAME newton_polynomial COMMAND test_cnewton -eq 2 --require-proof)
set_tests_properties(newton_polynomial PROPERTIES PASS_REGULAR_EXPRESSION "succeeded[.]")
add_test(NAME array_diagnostic COMMAND ${CMAKE_COMMAND}
  "-DPROGRAM=$<TARGET_FILE:test_array>" -DCASE=array -P "${CMAKE_CURRENT_LIST_DIR}/CheckKnown.cmake")
add_test(NAME newton_approximation COMMAND ${CMAKE_COMMAND}
  "-DPROGRAM=$<TARGET_FILE:test_cnewton>" -DCASE=newton -P "${CMAKE_CURRENT_LIST_DIR}/CheckKnown.cmake")

libis_test_driver(test_precision test/numerical/precision.c)
add_test(NAME precision COMMAND test_precision)
set_tests_properties(precision PROPERTIES TIMEOUT 30)

libis_test_driver(test_irpow test/numerical/irpow.c)
foreach(bits IN ITEMS 53 128 256 512)
  add_test(NAME irpow_${bits} COMMAND test_irpow ${bits})
  set_tests_properties(irpow_${bits} PROPERTIES TIMEOUT 15)
endforeach()

# Keep references to each supported symbol even in optimized builds.
set(api_source "${CMAKE_CURRENT_BINARY_DIR}/check_api.c")
file(STRINGS "${CMAKE_CURRENT_LIST_DIR}/public-symbols.txt" api_names)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_LIST_DIR}/public-symbols.txt")
set(api_body "#include <isys.h>\n#include <GeneralHashFunctions.h>\ntypedef void (*entry)(void);\nstatic entry volatile functions[] = {\n")
foreach(symbol IN LISTS api_names)
  string(APPEND api_body "(entry)&${symbol},\n")
endforeach()
string(APPEND api_body "};\nint main(void){ for(size_t i=0;i<sizeof functions/sizeof *functions;i++) if(!functions[i]) return 1; return 0; }\n")
file(CONFIGURE OUTPUT "${api_source}" CONTENT "${api_body}" @ONLY)
libis_test_driver(test_api "${api_source}")
add_test(NAME api_link COMMAND test_api)
libis_test_driver(test_errors test/unit/errors.c)
add_test(NAME error_boundary COMMAND test_errors)

foreach(driver IN ITEMS test_array test_cnewton)
  add_test(NAME ${driver}_invalid COMMAND ${CMAKE_COMMAND}
    "-DPROGRAM=$<TARGET_FILE:${driver}>" -DCASE=${driver} -P "${CMAKE_CURRENT_LIST_DIR}/CheckInvalid.cmake")
endforeach()


libis_test_driver(test_binary test/integration/binary.c)
foreach(mode IN ITEMS paths invalid write)
  add_test(NAME binary_${mode} COMMAND test_binary ${mode})
  set_tests_properties(binary_${mode} PROPERTIES TIMEOUT 15 LABELS integration)
endforeach()
libis_test_driver(test_records test/integration/records.c)
add_test(NAME binary_records COMMAND test_records)

foreach(name IN LISTS LIBIS_C_EXAMPLES)
  libis_test_driver(sample_${name} samples/c/${name}.c)
  add_test(NAME sample_${name} COMMAND sample_${name})
  set_tests_properties(sample_${name} PROPERTIES LABELS "samples;numerical" TIMEOUT 20)
endforeach()
libis_test_driver(test_faults test/integration/faults.c)
add_test(NAME io_fault_injection COMMAND test_faults)
libis_test_driver(test_stride test/numerical/stride.c)
add_test(NAME interval_solve_stride COMMAND test_stride)
set_tests_properties(interval_solve_stride PROPERTIES TIMEOUT 20 LABELS numerical)
libis_test_driver(test_mt19937 test/unit/mt19937.c)
add_test(NAME mt19937_sequence COMMAND test_mt19937)
set_tests_properties(mt19937_sequence PROPERTIES TIMEOUT 15 LABELS "unit;regression")
libis_test_driver(test_hash test/unit/hash.c)
add_test(NAME hash_compat COMMAND test_hash)
set_tests_properties(hash_compat PROPERTIES TIMEOUT 15 LABELS "unit;regression")
libis_test_driver(test_split test/unit/split.c)
add_test(NAME trimmed_strings COMMAND test_split)
libis_test_driver(test_api_compat test/api/compat.c)
add_test(NAME api_compat COMMAND test_api_compat)
set_tests_properties(api_link api_compat PROPERTIES LABELS "api;integration")
libis_test_driver(test_storage test/integration/storage.c)
add_test(NAME storage_boundaries COMMAND test_storage)
set_tests_properties(storage_boundaries PROPERTIES TIMEOUT 15 LABELS integration)
libis_test_driver(test_native_compat test/integration/native_compat.c)
add_test(NAME binary_native_compat COMMAND test_native_compat)
set_tests_properties(binary_native_compat PROPERTIES TIMEOUT 15 LABELS integration)

set_tests_properties(array_scalar newton_polynomial precision
  irpow_53 irpow_128 irpow_256 irpow_512 PROPERTIES LABELS numerical)
set_tests_properties(array_diagnostic newton_approximation test_array_invalid
  test_cnewton_invalid PROPERTIES LABELS diagnostic TIMEOUT 60)
set_tests_properties(error_boundary trimmed_strings PROPERTIES LABELS unit TIMEOUT 15)
set_tests_properties(binary_records io_fault_injection PROPERTIES LABELS integration TIMEOUT 30)
libis_test_driver(test_matrix_stride test/unit/matrix.c)
libis_test_driver(test_logarithms test/unit/logarithms.c)
libis_test_driver(test_lu test/numerical/lu.c)
add_test(NAME matrix_stride COMMAND test_matrix_stride)
add_test(NAME array_logarithms COMMAND test_logarithms)
add_test(NAME lu_pivot_and_singular COMMAND test_lu)
set_tests_properties(matrix_stride array_logarithms PROPERTIES LABELS unit TIMEOUT 15)
set_tests_properties(lu_pivot_and_singular PROPERTIES LABELS numerical TIMEOUT 15)

option(LIBIS_TEST_REPLACEMENT "Test modified compatible GMP/MPFR builds" OFF)
find_package(Python3 QUIET COMPONENTS Interpreter)
if(LIBIS_TEST_REPLACEMENT AND NOT Python3_Interpreter_FOUND)
  message(FATAL_ERROR "Replacement test requires Python 3")
endif()
if(Python3_Interpreter_FOUND)
  set(audit_dir "${CMAKE_CURRENT_SOURCE_DIR}/test/package")
  add_test(NAME dependency_modes COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/dependency_modes.py" "${CMAKE_COMMAND}" "${GMP_INCLUDE_DIR}"
    "${MPFR_INCLUDE_DIR}" "${GMP_LIBRARY}" "${MPFR_LIBRARY}")
  set_tests_properties(dependency_modes PROPERTIES LABELS "package;regression" TIMEOUT 90)
  if(GMP_LINK_KIND STREQUAL "SHARED" AND MPFR_LINK_KIND STREQUAL "SHARED" AND NOT CMAKE_CROSSCOMPILING)
    libis_test_driver(dependency_probe test/package/dependency_probe.c)
    target_link_libraries(dependency_probe PRIVATE ${CMAKE_DL_LIBS})
    add_test(NAME dependency_providers COMMAND dependency_probe)
    find_program(LIBIS_READOBJ llvm-readobj)
    if(LIBIS_READOBJ)
      set(provider_args --probe "$<TARGET_FILE:dependency_probe>" --reader "${LIBIS_READOBJ}"
        --headers "${GMP_INCLUDE_DIR}/gmp.h" "${MPFR_INCLUDE_DIR}/mpfr.h"
        --libs "${GMP_LIBRARY}" "${MPFR_LIBRARY}" --libis "$<TARGET_FILE:libis>")
      add_test(NAME dependency_report COMMAND "${Python3_EXECUTABLE}" -B
        "${audit_dir}/dependency_report.py" ${provider_args}
        --output "${CMAKE_CURRENT_BINARY_DIR}/dependencies-$<CONFIG>.json")
      if(LIBIS_TEST_REPLACEMENT)
        add_test(NAME dependency_replacement COMMAND "${Python3_EXECUTABLE}" -B
          "${audit_dir}/dependency_report.py" ${provider_args}
          --modified "${LIBIS_MODIFIED_GMP}" "${LIBIS_MODIFIED_MPFR}"
          --reports "${CMAKE_CURRENT_BINARY_DIR}/replacement-reports"
          --output "${CMAKE_CURRENT_BINARY_DIR}/replacement-$<CONFIG>.json")
      endif()
    endif()
  endif()
  if(LIBIS_TEST_REPLACEMENT AND (NOT TEST dependency_replacement OR
      NOT EXISTS "${LIBIS_MODIFIED_GMP}" OR NOT EXISTS "${LIBIS_MODIFIED_MPFR}"))
    message(FATAL_ERROR "Replacement test needs shared GMP/MPFR, llvm-readobj and both modified library paths")
  endif()
  add_test(NAME mit_license COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/mit_license.py")
  set_tests_properties(mit_license PROPERTIES LABELS "package;regression" TIMEOUT 30)
  add_test(NAME copyright_notices COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/copyright_notices.py")
  set_tests_properties(copyright_notices PROPERTIES LABELS "package;regression" TIMEOUT 30)
  add_test(NAME citation_metadata COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/citation.py")
  set_tests_properties(citation_metadata PROPERTIES LABELS "package;regression" TIMEOUT 30)
  configure_file(cmake/distribution/client/kit.h.in license_probe/kit.h @ONLY)
  libis_test_driver(license_versions cmake/distribution/client/diagnose.c)
  target_include_directories(license_versions PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/license_probe")
  add_test(NAME license_audit COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/license_audit.py" --probe "$<TARGET_FILE:license_versions>")
  add_test(NAME license_audit_regression COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/audit_regression.py")
  add_test(NAME final_audit_regression COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/final_audit_regression.py")
  set_tests_properties(license_audit license_audit_regression final_audit_regression PROPERTIES
    LABELS "package;regression" TIMEOUT 60)
  add_test(NAME license_delivery COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/license_delivery.py" "${CMAKE_COMMAND}")
  set_tests_properties(license_delivery PROPERTIES LABELS "package;regression" TIMEOUT 60)
  add_test(NAME license_documents COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/legal_docs.py"
    "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt")
  set_tests_properties(license_documents PROPERTIES LABELS "package;regression" TIMEOUT 30)
  add_test(NAME dependency_preflight COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/dependency_preflight.py")
  set_tests_properties(dependency_preflight PROPERTIES LABELS "package;regression" TIMEOUT 60)
  add_test(NAME dependency_metadata COMMAND "${Python3_EXECUTABLE}" -B
    "${audit_dir}/dependency_metadata_test.py")
  set_tests_properties(dependency_metadata PROPERTIES LABELS "package;regression" TIMEOUT 30)
  add_test(NAME lgpl_package COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/lgpl_check.py"
    "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt")
  set_tests_properties(lgpl_package PROPERTIES LABELS "package;regression" TIMEOUT 30)
  add_test(NAME mt19937_notice COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/mt_notice_check.py"
    "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt")
  set_tests_properties(mt19937_notice PROPERTIES LABELS "package;regression" TIMEOUT 30)
  if(NOT MSVC AND NOT CMAKE_CROSSCOMPILING AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_test(NAME public_header_compile COMMAND "${Python3_EXECUTABLE}" -B
      "${CMAKE_CURRENT_SOURCE_DIR}/test/api/header_compile.py" "${CMAKE_C_COMPILER}"
      "${GMP_INCLUDE_DIR}" "${MPFR_INCLUDE_DIR}")
    set_tests_properties(public_header_compile PROPERTIES LABELS "api;regression" TIMEOUT 180)
  endif()
  add_test(NAME public_header_sync COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/api/header_sync.py" "${CMAKE_COMMAND}" "${CMAKE_GENERATOR}")
  set_tests_properties(public_header_sync PROPERTIES LABELS "api;integration" TIMEOUT 90)
  add_test(NAME toolchain_selection COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/toolchain_selection.py")
  set_tests_properties(toolchain_selection PROPERTIES LABELS "package;static" TIMEOUT 90)
  add_test(NAME delivery_policy COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/delivery_policy_test.py")
  add_test(NAME matlab_source_policy COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/package/delivery_regression.py" SourcePolicy)
  set_tests_properties(delivery_policy matlab_source_policy PROPERTIES LABELS "matlab;package;regression" TIMEOUT 30)
  add_test(NAME native_mex_policy COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/matlab/check_native_links.py")
  set_tests_properties(native_mex_policy PROPERTIES LABELS "matlab;package;regression" TIMEOUT 30)
  add_test(NAME macos_mex_policy COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/matlab/check_macos_links.py")
  set_tests_properties(macos_mex_policy PROPERTIES LABELS "matlab;package;regression" TIMEOUT 30)
  add_test(NAME matlab_setup_mock COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/matlab/check_setup.py")
  # Windows verifies startup file ACLs in PowerShell for every recovery path.
  set(setup_test_timeout 30)
  if(WIN32)
    set(setup_test_timeout 1800)
  endif()
  set_tests_properties(matlab_setup_mock PROPERTIES LABELS "matlab;static;regression" TIMEOUT ${setup_test_timeout})
  add_test(NAME matlab_kit_contents COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/matlab/check_distribution.py")
  set_tests_properties(matlab_kit_contents PROPERTIES LABELS "matlab;package;regression" TIMEOUT 30)
  add_test(NAME matlab_dispatch_contract
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test/matlab/check_dispatch.py")
  set_tests_properties(matlab_dispatch_contract PROPERTIES LABELS "matlab;static" TIMEOUT 30)
endif()

# Exercise the installed library from a separate consumer cache.
if(NOT CMAKE_CROSSCOMPILING AND NOT IS_ABSOLUTE "${sample_dir}" AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}"
    AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}" AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_BINDIR}")
  configure_file(test/package/install.cmake.in package-test.cmake @ONLY)
  add_test(NAME installed_package COMMAND "${CMAKE_COMMAND}"
    "-Dconfig=$<CONFIG>" -P "${CMAKE_CURRENT_BINARY_DIR}/package-test.cmake")
  set_tests_properties(installed_package PROPERTIES LABELS "integration;package" TIMEOUT 180)
  if(Python3_Interpreter_FOUND)
    add_test(NAME docs_ai_example COMMAND "${CMAKE_COMMAND}"
      "-Dconfig=$<CONFIG>" -Dguide=ON -P "${CMAKE_CURRENT_BINARY_DIR}/package-test.cmake")
    set_tests_properties(docs_ai_example PROPERTIES LABELS "docs;integration;package" TIMEOUT 180)
  endif()
endif()

if(WIN32 AND BUILD_SHARED_LIBS AND Python3_Interpreter_FOUND)
  find_program(LIBIS_LLVM_READOBJ llvm-readobj)
  if(LIBIS_LLVM_READOBJ)
    add_test(NAME dll_exports COMMAND "${Python3_EXECUTABLE}" -B
      "${CMAKE_CURRENT_SOURCE_DIR}/test/api/check_dll.py"
      --reader "${LIBIS_LLVM_READOBJ}" "$<TARGET_FILE:libis>")
    set_tests_properties(dll_exports PROPERTIES LABELS "api;package" TIMEOUT 30)
  endif()
endif()

if(Python3_Interpreter_FOUND)
  add_test(NAME docs_license_guides COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/docs/license_guides.py")
  set_tests_properties(docs_license_guides PROPERTIES LABELS "docs;static;regression" TIMEOUT 15)
  add_test(NAME docs_index COMMAND "${Python3_EXECUTABLE}" -B
    "${CMAKE_CURRENT_SOURCE_DIR}/test/docs/check.py")
  set_tests_properties(docs_index PROPERTIES LABELS "docs;static" TIMEOUT 15)
  find_program(LIBIS_DOXYGEN doxygen)
  find_program(LIBIS_MAKE NAMES gmake make mingw32-make)
  if(LIBIS_DOXYGEN AND LIBIS_MAKE)
    add_test(NAME docs_generate COMMAND "${Python3_EXECUTABLE}" -B
      "${CMAKE_CURRENT_SOURCE_DIR}/test/docs/check.py"
      --make "${LIBIS_MAKE}" --doxygen "${LIBIS_DOXYGEN}")
    set_tests_properties(docs_generate PROPERTIES LABELS "docs;integration" TIMEOUT 180)
  endif()
endif()

libis_test_driver(test_manual test/numerical/manual.c)
add_test(NAME manual_contracts COMMAND test_manual)
set_tests_properties(manual_contracts PROPERTIES LABELS "docs;numerical" TIMEOUT 15)

foreach(case IN ITEMS interval_bounds interval_operations api_shapes api_review array_ops complex_qr eigenpairs bigint_arithmetic jacobian)
  libis_test_driver(test_${case} test/numerical/${case}.c)
  add_test(NAME ${case} COMMAND test_${case})
  set_tests_properties(${case} PROPERTIES LABELS numerical TIMEOUT 15)
endforeach()
add_test(NAME deig_repeated COMMAND test_deig -t4 -n 5)
set_tests_properties(deig_repeated PROPERTIES LABELS "regression;numerical" TIMEOUT 30)
if(Python3_Interpreter_FOUND)
  add_test(NAME newton_residual COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/test/numerical/newton.py" "$<TARGET_FILE:test_cnewton>")
  set_tests_properties(newton_residual PROPERTIES LABELS numerical TIMEOUT 70)
endif()

# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# Check the current failure modes separately from the raw tests.
if(CASE STREQUAL "newton")
  set(args --require-proof)
endif()
execute_process(COMMAND "${PROGRAM}" ${args} RESULT_VARIABLE code
  OUTPUT_VARIABLE out ERROR_VARIABLE err TIMEOUT 30)
if(CASE STREQUAL "array")
  if(NOT "${code}" STREQUAL "1" OR NOT err MATCHES "libis_array_mul returned NULL for x[(]2x1x2[)] and y[(]1x2x1[)]")
    message(FATAL_ERROR "Unexpected array result (${code}): ${out} ${err}")
  endif()
elseif(CASE STREQUAL "newton")
  if(NOT "${code}" STREQUAL "3" OR NOT out MATCHES "x[*]==[^#]*9[.]99592[0-9]+e-0+1[^#]*2[.]85617[0-9]+e-0+2" OR NOT out MATCHES "failed[.]")
    message(FATAL_ERROR "Newton result changed (${code}). Review the known-failure label. ${out} ${err}")
  endif()
else()
  message(FATAL_ERROR "Unknown test case")
endif()

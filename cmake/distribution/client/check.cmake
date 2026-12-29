# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
execute_process(COMMAND "${program}" RESULT_VARIABLE status OUTPUT_VARIABLE actual)
string(REPLACE "\r\n" "\n" actual "${actual}")
if(NOT status STREQUAL "0" OR NOT actual STREQUAL "difference = 1\n")
  message(FATAL_ERROR "Unexpected client result (${status}): ${actual}")
endif()
message(STATUS "${actual}")

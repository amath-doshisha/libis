# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
.PHONY: all clean
MEX_API ?= R2018a
BUILD_DIR ?= build
all:
	$(MAKE) -C .. mex
clean:
	$(MAKE) -C .. clean BUILD_DIR="$(BUILD_DIR)/mex-$(MEX_API)"

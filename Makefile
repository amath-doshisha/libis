# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
BUILD_DIR ?= build
PREFIX ?= $(CURDIR)/out
CMAKE ?= cmake
CMAKE_ARGS ?=
CONFIG ?= Release
MEX_API ?= R2018a

.PHONY: all configure test install clean prog mex docs headers check-headers
all: configure
	$(CMAKE) --build "$(BUILD_DIR)" --config $(CONFIG)
headers check-headers:
	$(MAKE) -C src $@
configure:
	$(CMAKE) -S . -B "$(BUILD_DIR)" -DCMAKE_BUILD_TYPE=$(CONFIG) $(CMAKE_ARGS)
test: all
	ctest --test-dir "$(BUILD_DIR)" -C $(CONFIG) --output-on-failure
install: all
	$(CMAKE) --install "$(BUILD_DIR)" --config $(CONFIG) --prefix "$(PREFIX)"
prog:
	$(CMAKE) -S . -B "$(BUILD_DIR)" -DCMAKE_BUILD_TYPE=$(CONFIG) -DLIBIS_BUILD_PROGRAMS=ON $(CMAKE_ARGS)
	$(CMAKE) --build "$(BUILD_DIR)" --config $(CONFIG) --target libis_programs
mex:
	$(CMAKE) -S . -B "$(BUILD_DIR)/mex-$(MEX_API)" -DCMAKE_BUILD_TYPE=$(CONFIG) -DLIBIS_BUILD_MEX=ON -DLIBIS_MEX_API=$(MEX_API) $(CMAKE_ARGS)
	$(CMAKE) --build "$(BUILD_DIR)/mex-$(MEX_API)" --config $(CONFIG) --target multi_mex
docs:
	$(MAKE) -C docs
clean:
	@if test -f "$(BUILD_DIR)/CMakeCache.txt"; then $(CMAKE) --build "$(BUILD_DIR)" --config $(CONFIG) --target clean; fi

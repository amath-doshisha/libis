# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# Shared by src/, prog/ and test/. Use the compiler target, not the host CPU.
ifeq ($(MSYSTEM),CLANG64)
  ifeq ($(origin CC),default)
    CC := clang
  endif
endif
LIBIS_TRIPLE := $(shell $(CC) $(ARC) -dumpmachine 2>/dev/null)
LIBIS_CPU := $(firstword $(subst -, ,$(LIBIS_TRIPLE)))
LIBIS_VERSION := $(shell $(CC) --version 2>/dev/null | head -n 1)
LIBIS_COMPILER := $(if $(findstring clang,$(LIBIS_VERSION)),clang,gcc)

ifneq ($(findstring -apple-darwin,$(LIBIS_TRIPLE)),)
  LIBIS_CPU := $(if $(filter aarch64,$(LIBIS_CPU)),arm64,$(LIBIS_CPU))
  ifeq ($(LIBIS_COMPILER),clang)
    LIBIS_COMPILER := $(if $(findstring Apple,$(LIBIS_VERSION)),appleclang,llvm)
  endif
  LIBIS_TARGET := macos/$(LIBIS_CPU)/$(LIBIS_COMPILER)
  ifeq ($(LIBIS_CPU),x86_64)
    LIBIS_FALLBACK := ../lib/macos/universal2/appleclang/libis.a
  endif
else ifneq ($(findstring -linux-gnu,$(LIBIS_TRIPLE)),)
  LIBIS_TARGET := linux/$(LIBIS_CPU)/$(LIBIS_COMPILER)
else ifeq ($(MSYSTEM)-$(LIBIS_CPU)-$(LIBIS_COMPILER),UCRT64-x86_64-gcc)
  LIBIS_TARGET := windows/x64/ucrt64
else ifeq ($(MSYSTEM)-$(LIBIS_CPU)-$(LIBIS_COMPILER),CLANG64-x86_64-clang)
  LIBIS_TARGET := windows/x64/clang64
else
  LIBIS_TARGET := local/$(LIBIS_TRIPLE)/$(LIBIS_COMPILER)
endif

LIBIS_BUILD := ../build/legacy/$(LIBIS_TARGET)
LIBIS_LOCAL := $(LIBIS_BUILD)/libis.a
LIBIS_PREBUILT := ../lib/$(LIBIS_TARGET)/libis.a
LIBIS_ARCHIVE ?= $(or $(wildcard $(LIBIS_LOCAL)),$(wildcard $(LIBIS_PREBUILT)),$(LIBIS_FALLBACK),$(LIBIS_LOCAL))

LIBIS_HEADER_LIST := ../cmake/public-headers.txt
LIBIS_HEADER_NAMES := $(shell tr -d '\r' < $(LIBIS_HEADER_LIST))
LIBIS_HEADER_SOURCES := $(addprefix ../src/,$(LIBIS_HEADER_NAMES))

# Executables keep their traditional names when the chosen archive changes.
# Relink even if the newly selected archive is older than the executable.
ifdef LIBIS_CONSUMER
.DEFAULT_GOAL := all
LIBIS_LINK_RECORD = ../build/legacy/$(LIBIS_CONSUMER)/$@.link
LIBIS_LINK_COMMAND = $(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)
.PHONY: force-link-check public-headers
public-headers:
	@$(MAKE) -C ../src headers

# A timestamp alone misses rapid switches on Make versions with second resolution.
# Verify registered archives once per Make invocation, including the Universal fallback.
ifneq ($(filter ../lib/%,$(LIBIS_ARCHIVE)),)
ifneq ($(wildcard $(LIBIS_ARCHIVE)),)
LIBIS_PYTHON ?= python3
.PHONY: verify-static-archive
verify-static-archive:
	@$(LIBIS_PYTHON) -B ../cmake/distribution/register_static.py --require-archive "$(LIBIS_ARCHIVE)"
force-link-check: verify-static-archive
endif
endif

define libis_link
	@mkdir -p "$(dir $(LIBIS_LINK_RECORD))"
	@if test ! -f "$@" || test -n "$(filter-out force-link-check,$?)" || \
	    ! printf '%s\n' "$(LIBIS_LINK_COMMAND)" | cmp -s - "$(LIBIS_LINK_RECORD)"; then \
	  echo "$(LIBIS_LINK_COMMAND)"; \
	  $(LIBIS_LINK_COMMAND) && printf '%s\n' "$(LIBIS_LINK_COMMAND)" > "$(LIBIS_LINK_RECORD)"; \
	fi
endef

$(LIBIS_ARCHIVE):
	@echo "Missing $@. Run make -C ../src install CC='$(CC)' or set LIBIS_ARCHIVE." >&2
	@exit 1
endif

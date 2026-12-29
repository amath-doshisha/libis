# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# Use the same compiler selection as src/ unless CC is specified.
LIBIS_CONSUMER := prog
include ../lib/legacy.mk
CPPFLAGS += -I../include $(shell pkg-config --cflags gmp mpfr 2>/dev/null)
CFLAGS += -Wall -Wextra -Werror
LDLIBS += $(LIBIS_ARCHIVE) $(shell pkg-config --libs mpfr gmp 2>/dev/null || echo -lmpfr -lgmp) -lm

VPATH := generate:display:transform:eigen:nonlinear
PROGS := $(basename $(notdir $(wildcard */*.c)))
BUILD_DIR ?= ../build/programs

.PHONY: all check clean
all: $(PROGS)

$(PROGS): %: %.c common/options.h $(LIBIS_HEADER_SOURCES) $(LIBIS_HEADER_LIST) Makefile ../lib/legacy.mk $(LIBIS_ARCHIVE) force-link-check | public-headers
	$(libis_link)

check:
	cmake -S .. -B "$(BUILD_DIR)" -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
	cmake --build "$(BUILD_DIR)" --config Release --target libis_programs
	ctest --test-dir "$(BUILD_DIR)" -C Release -L cli --output-on-failure

clean:
	rm -f $(PROGS) $(addsuffix .o,$(PROGS))

# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
######

ARC=
include ../lib/legacy.mk
GCC=$(CC)
INST_DIR_INC=../include
INST_DIR_LIB ?= $(LIBIS_BUILD)
CFLAGS=$(ARC) -I. $(shell pkg-config --cflags gmp mpfr 2>/dev/null) -Wall -Wextra -Wcast-align -O3 -funroll-loops

##################################################################

SHARE_HDRS := $(LIBIS_HEADER_NAMES)
PRIVATE_LIST := ../cmake/private-headers.txt
PRIVATE_HDRS := $(shell tr -d '\r' < $(PRIVATE_LIST))

SHARE_SRCS := $(shell cat sources.txt)

HDRS = $(SHARE_HDRS)
OBJS = $(addprefix $(LIBIS_BUILD)/obj/,$(SHARE_SRCS:.c=.o))
PROG = $(LIBIS_BUILD)/obj/libis.a

.PHONY: all headers check-headers validate-headers install clean
all: headers $(PROG)

validate-headers:
	@test ! -L ../include && test ! -L $(LIBIS_HEADER_LIST) && test ! -L $(PRIVATE_LIST)
	@test -n "$(SHARE_HDRS)" && test -n "$(PRIVATE_HDRS)"
	@LC_ALL=C awk '{ sub(/\r$$/, "") } !/^[A-Za-z_][A-Za-z_0-9]*[.]h$$/ || seen[tolower($$0)]++ { exit 1 }' $(LIBIS_HEADER_LIST) $(PRIVATE_LIST)
	@for h in $(SHARE_HDRS) $(PRIVATE_HDRS); do test -f "$$h" && test ! -L "$$h" || exit 1; done
	@find . -name '*.[hH]' ! -name '.#*' -print | while IFS= read -r h; do \
	  case " $(SHARE_HDRS) $(PRIVATE_HDRS) " in *" $${h#./} "*) ;; *) echo "Unclassified: $$h" >&2; exit 1;; esac; done
	@for h in ../include/* ../include/.[!.]* ../include/..?*; do \
	  test ! -L "$$h" || exit 1; test -e "$$h" || continue; \
	  test -f "$$h" || exit 1; case " $(SHARE_HDRS) " in *" $${h##*/} "*) ;; *) echo "Unexpected: $$h" >&2; exit 1;; esac; done
	@awk 'NR==FNR {sub(/\r$$/,""); priv[$$0]=1; next} /^[[:space:]]*#[[:space:]]*include[[:space:]]*[<"]/ {split($$0,a,/[<>"]/); sub(/^.*\//,"",a[2]); if (a[2] in priv) exit 1}' $(PRIVATE_LIST) $(SHARE_HDRS)

headers: validate-headers
	@mkdir -p ../include
	@set -e; for h in $(SHARE_HDRS); do \
	  if ! cmp -s "$$h" "../include/$$h"; then \
	    cp "$$h" "../include/.$$h.$$$$"; mv -f "../include/.$$h.$$$$" "../include/$$h"; \
	  fi; \
	done

check-headers: validate-headers
	@for h in $(SHARE_HDRS); do cmp "$$h" "../include/$$h" || exit 1; done

install: headers $(PROG) $(HDRS)
	mkdir -p "$(INST_DIR_INC)"
	@if test "$$(cd "$(INST_DIR_INC)" && pwd -P)" != "$$(cd ../include && pwd -P)"; then \
	  cp -vf $(addprefix ../include/,$(SHARE_HDRS)) "$(INST_DIR_INC)"; fi
	mkdir -p "$(INST_DIR_LIB)"
	cp -vf $(PROG) "$(INST_DIR_LIB)"

##################################################################

$(PROG): $(OBJS) sources.txt
	$(RM) "$@"
	$(AR) rcs "$@" $(OBJS)

$(LIBIS_BUILD)/obj/%.o: %.c $(wildcard *.h) Makefile ../lib/legacy.mk
	@mkdir -p "$(@D)"
	$(GCC) $(CPPFLAGS) $(CFLAGS) -c $< -o "$@"

clean:
	$(RM) $(OBJS) "$(PROG)"

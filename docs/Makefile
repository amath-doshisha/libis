# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
DOXYGEN ?= doxygen
PYTHON ?= python3
.PHONY: all ja en check-doxygen
all: ja en

GUIDES = $(addprefix guides/,$(addsuffix $(SUFFIX),manual ai api binary license))
ja: SUFFIX = .ja.md
ja: LANGUAGE = Japanese
ja: DEST = ../build/docs
en: SUFFIX = .md
en: LANGUAGE = English
en: DEST = ../build/docs/en

check-doxygen:
	@"$(PYTHON)" -B check_doxygen.py "$(DOXYGEN)"

ja en: check-doxygen
	@mkdir -p "$(DEST)"
	@{ cat doxygen.config && printf '\n%s\n' \
	  'OUTPUT_LANGUAGE = $(LANGUAGE)' 'ENABLED_SECTIONS = $@' \
	  'OUTPUT_DIRECTORY = $(DEST)' 'WARN_LOGFILE = $(DEST)/warnings.log' \
	  'FILTER_PATTERNS = "*.md=$(PYTHON) -B finish.py --filter" "*.c=$(PYTHON) -B finish.py --source $@"' \
	  'INPUT = ../src $(wildcard ../src/*/) $(GUIDES) ../samples/c' \
	  'USE_MDFILE_AS_MAINPAGE = guides/manual$(SUFFIX)' \
	  'EXAMPLE_PATH = ../samples/c' 'GENERATE_XML = YES' 'XML_PROGRAMLISTING = NO' \
	  'HTML_EXTRA_FILES = ../cmake/public-symbols.txt guides/unavailable.txt'; } | "$(DOXYGEN)" -
	"$(PYTHON)" -B finish.py "$(DEST)/html" $@

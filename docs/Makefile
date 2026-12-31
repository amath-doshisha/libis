# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
DOXYGEN ?= doxygen
PYTHON ?= python3
.PHONY: all ja en check-doxygen
all: ja en
	cp pages/index.html "$(DEST)/index.html"

GUIDES = $(addprefix guides/,$(addsuffix $(SUFFIX),manual ai api binary license))
ja: SUFFIX = .ja.md
ja: LANGUAGE = Japanese
DEST = ../build/docs
en: SUFFIX = .md
en: LANGUAGE = English

check-doxygen:
	@"$(PYTHON)" -B doxygen/check_doxygen.py "$(DOXYGEN)"

ja en: check-doxygen
	@mkdir -p "$(DEST)/xml"
	@{ cat doxygen/Doxyfile && printf '\n%s\n' \
	  'OUTPUT_LANGUAGE = $(LANGUAGE)' 'ENABLED_SECTIONS = $@' \
	  'OUTPUT_DIRECTORY = $(DEST)' 'HTML_OUTPUT = $@' 'XML_OUTPUT = xml/$@' 'WARN_LOGFILE = $(DEST)/warnings-$@.log' \
	  'FILTER_PATTERNS = "*.md=$(PYTHON) -B doxygen/finish.py --filter" "*/matlab/*.c=$(PYTHON) -B doxygen/matlab.py $@" "*.m=$(PYTHON) -B doxygen/matlab.py $@" "*.c=$(PYTHON) -B doxygen/finish.py --source $@"' \
	  'INPUT = ../src $(wildcard ../src/*/) $(GUIDES) ../samples/c' \
	  'USE_MDFILE_AS_MAINPAGE = guides/manual$(SUFFIX)' \
	  'EXAMPLE_PATH = ../samples/c' 'GENERATE_XML = YES' 'XML_PROGRAMLISTING = NO' \
	  'HTML_EXTRA_FILES = ../cmake/public-symbols.txt ../cmake/unavailable-symbols.txt'; } | "$(PYTHON)" -B doxygen/matlab.py --build "$(DOXYGEN)"
	"$(PYTHON)" -B doxygen/finish.py "$(DEST)/$@" $@

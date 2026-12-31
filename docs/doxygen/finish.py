# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Repair missing alphabetical links in generated Doxygen indexes."""
from pathlib import Path
import re
import sys
import shutil
from catalog import catalog


def repair(html):
    # Some Doxygen versions sort '_' before A but link it as the last page.
    for base in ("globals", "globals_defs", "globals_type", "globals_vars"):
        page = html / (base + ".html")
        if not page.exists():
            continue
        text = page.read_text(encoding="utf-8")
        if 'id="index__5F"' in text and (html / (base + "_a.html")).exists():
            for part in [page, *html.glob(base + "_?.html")]:
                data = part.read_text(encoding="utf-8")
                data = data.replace(f'href="{base}__.html#index__"',
                                    f'href="{base}.html#index__5F"')
                data = data.replace(f'href="{base}.html#index_a"',
                                    f'href="{base}_a.html#index_a"')
                part.write_text(data, encoding="utf-8")
        elif 'href="#index_' in text and 'id="index_' not in text:
            # A short, single-page list may have links but no letter headings.
            for letter in set(re.findall(r'href="#index_(\w)"', text)):
                text = re.sub(r'<li>(?=' + letter + ')', f'<li id="index_{letter}">',
                              text, count=1, flags=re.I)
            page.write_text(text, encoding="utf-8")


def guide_links(page, html=None):
    """Keep repository references usable in a standalone HTML tree."""
    root = Path(__file__).resolve().parents[2]

    def local_copy(match):
        source = (page.parent / match.group(1)).resolve()
        if source == root / "cmake/unavailable-symbols.txt":
            return "](unavailable-symbols.txt)"
        relative = source.relative_to(root).as_posix()
        if relative.replace(".ja.md", ".md") not in {
            "LICENSE", "THIRD-PARTY.md", "matlab/DISTRIBUTION.md",
            "cmake/licenses/MT19937.txt", "cmake/licenses/GeneralHashFunctions.txt",
            "cmake/licenses/README.md", "cmake/licenses/GPL-3.0.txt", "cmake/licenses/LGPL-3.0.txt",
            "CMakePresets.json", "NOTICE.md", "lib/README.md", "test/README.md",
            "samples/README.md", "samples/examples.cmake", "src/isys.h",
            "src/README.md", "src/sources.txt",
            "cmake/public-headers.txt", "cmake/public-symbols.txt",
        } and not re.fullmatch(r"samples/c/\w+\.c", relative):
            raise ValueError(f"Unexpected guide resource: {relative}")
        target = "references/" + relative + ".txt"
        if html:
            dest = html / target
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, dest)
        return f"]({target})"

    text = page.read_text(encoding="utf-8")
    text = re.sub(r"(?m)^\[(?:English|日本語版)\]\([^)]+\)$", "", text)
    if page.name in ("manual.md", "manual.ja.md"):
        text = text.replace("\n", "\n\n@ref matlab_api\n", 1)
    return re.sub(r"\]\((\.\./[^)]+)\)", local_copy, text)


def source_language(source, language):
    """Select bilingual comments before Doxygen 1.9.8 drops their details."""
    active = True
    for line in source.splitlines(keepends=True):
        directive = line.strip()
        if directive == "@if en":
            active = language == "en"
        elif directive == "@else":
            active = not active
        elif directive == "@endif":
            active = True
        elif active:
            yield line
            continue
        # Keep source line numbers stable in generated links.
        yield "\n"


if __name__ == "__main__":
    if sys.argv[1] == "--source":
        source = Path(sys.argv[3]).read_text(encoding="utf-8")
        sys.stdout.buffer.write("".join(source_language(source, sys.argv[2])).encode("utf-8"))
    elif sys.argv[1] == "--filter":
        sys.stdout.buffer.write(guide_links(Path(sys.argv[2])).encode("utf-8"))
    else:
        html = Path(sys.argv[1])
        english = sys.argv[2] == "en"
        guides = Path(__file__).resolve().parents[1] / "guides"
        for name in ("ai.md", "license.md"):
            guide_links(guides / (name if english else name.replace(".md", ".ja.md")), html)
        repair(html)
        catalog(html, english)

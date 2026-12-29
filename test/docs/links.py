# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Audit local HTML targets and the public C function index in Doxygen output."""
from html import unescape
from functools import lru_cache
import re
from urllib.parse import unquote, urlsplit

ATTR = re.compile(r'\b(href|src|id|name)="([^"]*)"')
FUNCTION = re.compile(r'<a [^>]*href="([^"]+)"[^>]*>([A-Za-z_]\w*)</a>\s*\(')


def audit(html, symbols):
    html = html.resolve()

    @lru_cache(maxsize=None)
    def target(parent, path):
        dest = (parent / unquote(path)).resolve()
        return dest if html in dest.parents and dest.is_file() else None

    targets = {}
    references = set()
    names = set()
    for page in html.rglob("*.html"):
        text = page.read_text(encoding="utf-8")
        ids = targets[page] = set()
        for attr, value in ATTR.findall(text):
            value = unescape(value)
            if attr in ("id", "name"):
                ids.add(value)
            else:
                references.add((page.parent, page.name + value if value.startswith("#") else value))
        if page.name.endswith("_8c.html"):
            names.update(name for link, name in FUNCTION.findall(text) if link)
    missing = symbols - names
    if missing:
        raise ValueError(f"{len(missing)} missing functions: {sorted(missing)[:10]}")
    broken = []
    for parent, value in references:
        url = urlsplit(value)
        if url.scheme or url.netloc or not url.path:
            continue
        dest = target(parent, url.path)
        if dest is None:
            broken.append(value)
        elif url.fragment and dest in targets and unquote(url.fragment) not in targets[dest]:
            broken.append(value)
    if broken:
        raise ValueError(f"{len(broken)} broken references: {sorted(broken)[:25]}")
    print(f"{len(targets)} HTML pages, {len(symbols)} public functions")

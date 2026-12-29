# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check each language independently, without following language switches."""
import json
import re
from pathlib import Path


def check_sections(text, name):
    """Reject empty leaf sections, ignoring markup and headings in examples."""
    visible = re.sub(r'^ {0,3}(`{3,}|~{3,})[^\n]*\n.*?^ {0,3}\1[ \t]*$', 'example',
                     text, flags=re.M | re.S)
    visible = re.sub(r'<!--.*?-->|<a\s+[^>]*>\s*</a>', '', visible, flags=re.S)
    headings = list(re.finditer(r'^ {0,3}(#{1,6})[ \t]+[^\n]*', visible, re.M))
    for i, title in enumerate(headings):
        following = headings[i+1] if i+1 < len(headings) else None
        if following and len(following[1]) > len(title[1]):
            continue
        if not visible[title.end():following.start() if following else None].strip():
            raise ValueError(f'{name}: empty section {title[0]}')


def structure(text):
    """Compare navigation and procedures outside literal examples."""
    prose = re.sub(r'^```.*?^```', '', text, flags=re.M | re.S)
    anchors = re.findall(r'<a\s+id="([^"]+)"', prose)
    if len(anchors) != len(set(anchors)):
        raise ValueError("Duplicate document anchor")
    return {
        "sections": re.findall(r'^(#+) (\d+(?:\.\d+)*)?', prose, re.M),
        "steps": re.findall(r'^\*\*(\d+\.\d+(?:\.\d+)*)', prose, re.M),
        "anchors": anchors,
        "named files": set(re.findall(
            r'(?<![A-Za-z0-9_.-])([A-Za-z_][A-Za-z0-9_-]*\.(?:json|sha256|cmake|txt|py|m|c|h|md))\b',
            prose.replace('.ja.md', '.md'))),
        "table rows": len(re.findall(r'^\|', prose, re.M)),
        "references": set(re.findall(r'\]\(([^) ]+)\)', prose.replace('.ja.md', '.md'))),
    }

def check(root):
    root = root.resolve()
    def load(name):
        return json.loads((root / "cmake/distribution" / name).read_bytes())

    documents = load("documents.json")
    bases = set(documents)
    if len(bases) != 26 or len(documents) != len(bases):
        raise ValueError("Expected 26 document pairs")
    if load("selection.json")["source"] != "HEAD":
        bases.remove("matlab/preview/README")
    graph = {}
    errors = []
    for base in sorted(bases):
        examples = []
        layouts = []
        for ext, other in ((".md", ".ja.md"), (".ja.md", ".md")):
            doc = root / (base + ext)
            if not doc.resolve().is_relative_to(root):
                raise ValueError(f"Document outside repository: {doc}")
            text = doc.read_text(encoding="utf-8")
            check_sections(text, doc)
            layouts.append(structure(text))
            prose = re.sub(r'^```.*?^```', '', text, flags=re.M | re.S)
            for label, ref in re.findall(r'\[([^\]\n]+)\]\(([^) ]+)\)', prose):
                number = re.search(r'(?:^|手順\s*|\bstep\s+)(\d+(?:\.\d+)+)', label, re.I)
                if not number or ':' in ref:
                    continue
                path, _, fragment = ref.partition('#')
                target = (doc.parent / path).resolve() if path else doc
                expected = 'step-' + number[1].replace('.', '-')
                if target == root / ('README' + ext) and fragment != expected:
                    errors.append(f"{doc}: {label} links to {ref}, expected #{expected}")
            refs = re.findall(r'\]\(([^) ]+)\)', text)
            if Path(base).name + other not in refs:
                errors.append(f"{base}{ext}: missing switch")
            blocks = re.findall(r'^```(\w*)\n(.*?)^```', text, re.M | re.S)
            examples.append([(lang, re.sub(r'(?m)^% .*$', '%', re.sub(r'; % .*', ';', body)) if lang == 'matlab' else body)
                             for lang, body in blocks])
            links = graph[base + ext] = set()
            for ref in refs:
                name, _, anchor = ref.partition("#")
                if ":" in name:
                    continue
                target = (doc.parent / name).resolve() if name else doc
                if not target.is_relative_to(root):
                    errors.append(f"{base}{ext}: outside repository {ref}")
                    continue
                if not target.exists() or (anchor and f'id="{anchor}"' not in target.read_text(encoding="utf-8")):
                    errors.append(f"{base}{ext}: unresolved {ref}")
                if target.suffix == ".md" and target != root / (base + other):
                    path = target.relative_to(root).as_posix()
                    if path.endswith(".ja.md") != (ext == ".ja.md"):
                        errors.append(f"{base}{ext}: language mismatch {ref}")
                    links.add(path)
        for key, value in layouts[0].items():
            if value != layouts[1][key]:
                detail = ""
                if isinstance(value, set):
                    detail = f" {sorted(value ^ layouts[1][key])}"
                errors.append(f"{base}: differing {key}{detail}")
        if examples[0] != examples[1]:
            errors.append(f"{base}: differing examples")
        if graph[base + ".md"] != {n.replace(".ja.md", ".md") for n in graph[base + ".ja.md"]}:
            errors.append(f"{base}: differing documents linked")
    for ext in (".md", ".ja.md"):
        seen = set()
        todo = ["README" + ext]
        while todo:
            key = todo.pop()
            seen.add(key)
            todo.extend(graph.get(key, set()) - seen)
        missing = {base + ext for base in bases} - seen
        if missing:
            errors.append(f"Unreachable: {sorted(missing)}")
    if errors:
        raise ValueError("\n".join(errors))


if __name__ == "__main__":
    check(Path(__file__).resolve().parents[2])

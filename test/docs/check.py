# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check the offline entry point and optionally generate docs in isolation."""
import argparse
import json
from html import unescape
import re
import runpy
import sys
from html.parser import HTMLParser
from pathlib import Path
from license_guides import REFERENCES
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from links import audit
import editions

ROOT = Path(__file__).resolve().parents[2]


class GuideLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = set()

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        if tag == "a":
            self.links.add(attributes["href"])
        if tag == "meta" and attributes.get("http-equiv", "").lower() == "refresh":
            raise ValueError("Offline entry point must not redirect")


def check_readme_steps():
    editions = ("README.md", "README.ja.md")
    examples = []
    for name, other in zip(editions, reversed(editions)):
        text = (ROOT / name).read_text(encoding="utf-8")
        steps = re.findall(r'^## (\d+)\. ', text, re.M)
        anchors = re.findall(r'^<a id="step-(\d+)"></a>$', text, re.M)
        if steps != list("123456789") or anchors != steps or f"]({other})" not in text:
            raise ValueError(f"Check step numbering and language link in {name}")
        sections = re.findall(r'^(?:\*\*|### )(\d+(?:\.\d+)+)', text, re.M)
        for number in sections:
            anchor = "step-" + number.replace(".", "-")
            if not re.search(rf'^<a id="{anchor}"></a>\s+(?:\*\*|### ){re.escape(number)}(?![\d.])', text, re.M):
                raise ValueError(f"{name}: misplaced subsection {number}")
        if len(sections) != len(set(sections)):
            raise ValueError(f"{name}: duplicate subsection")
        paths = re.findall(r'\|((?:\[\d\]\(#step-\d\)(?: → )?)+)\|', text)
        if len(paths) not in (2, 3) or any(a != b for a,b in re.findall(r'\[(\d)\]\(#step-(\d)\)', text)):
            raise ValueError(f"Check navigation in {name}")
        examples.append((paths, re.findall(r'^```(\w+)\n(.*?)^```$', text, re.M | re.S)))
    if not examples[0][1] or examples[0] != examples[1]:
        raise ValueError("README routes or example commands differ between languages")


def check_doxygen_versions():
    validate = runpy.run_path(str(ROOT / "docs/doxygen/check_doxygen.py"))["validate"]
    for version in ("1.9.8", "1.18.1", "1.19.0 (development)"):
        validate(version)
    for version in ("1.18.0", "1.18.0 (packaged)", "1.18.0-1", "", "unknown"):
        try:
            validate(version)
        except ValueError:
            continue
        raise ValueError(f"Unexpectedly accepted Doxygen {version!r}")


def check_index():
    check_doxygen_versions()
    editions.check(ROOT)
    check_readme_steps()
    docs = ROOT / "docs"
    parser = GuideLinks()
    parser.feed((docs / "pages/index.html").read_text(encoding="utf-8"))
    parser.close()
    guides = docs / "guides"
    pages = {name + suffix for name in ("manual","api","ai","binary","license")
             for suffix in (".md",".ja.md")}
    if pages != {p.relative_to(guides).as_posix() for p in guides.rglob("*.md")}:
        raise ValueError("English and Japanese guides differ in scope")
    if parser.links != {"./ja/index.html", "./en/index.html"}:
        raise ValueError(f"Invalid language selector: {parser.links}")
    for suffix in (".md", ".ja.md"):
        index = (docs / ("README" + suffix)).read_text(encoding="utf-8")
        for name in ("manual", "api", "ai", "binary", "license"):
            guide = "guides/" + name + suffix
            if f"]({guide})" not in index or not (docs / guide).read_text(encoding="utf-8").strip():
                raise ValueError(f"Missing or empty guide: {guide}")
    return check_ai_guides(guides)


def check_commands(page, blocks):
    install, app, library, windows, msys = (blocks[i][1] for i in (0, 3, 5, 6, 7))
    presets = json.loads((ROOT / "CMakePresets.json").read_text(encoding="utf-8"))
    for group in ("configurePresets", "buildPresets", "testPresets"):
        entries = {p["name"]: p for p in presets[group]}
        for name in ("msvc", "ucrt64", "clang64"):
            if name not in entries or entries[name].get("configurePreset", name) != name:
                raise ValueError(f"Invalid {group} entry: {name}")
    if (re.findall(r"--preset\s+(\S+)", windows) != ["msvc"] * 3 or
            re.findall(r"--preset\s+(\S+)", msys) != ['"$preset"'] * 3 or
            re.findall(r"(\w+)\) preset=(\w+)", msys) !=
            [("UCRT64", "ucrt64"), ("CLANG64", "clang64")]):
        raise ValueError(f"Wrong Windows preset selection in {page}")

    # Follow the default GNUInstallDirs layout used by the documented commands.
    project = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    match = re.search(r'set\(sample_dir "\$\{CMAKE_INSTALL_DATADIR\}/([^"]+)"\)', project)
    if not match:
        raise ValueError("Cannot verify installed samples directory")
    samples = "build/local/share/" + match[1]
    for script, source, build in [(install, ".", "build/repro"), (install, samples, "build/check"),
                                  (app, "build/ai-src", "build/ai"), (library, ".", "build/tests")]:
        if (f"cmake -S {source} -B {build} " not in script or
                f"cmake --build {build} " not in script or
                (build != "build/repro" and f"ctest --test-dir {build} " not in script)):
            raise ValueError(f"Wrong source/build path for {build} in {page}")
    if ('cmake --install build/repro --config Release --prefix "$PWD/build/local"' not in install
            or any('-DCMAKE_PREFIX_PATH="$PWD/build/local"' not in s for s in (app, install))):
        raise ValueError(f"Inconsistent install prefix in {page}")


def check_roles(page, text):
    roles = [
        (("スカラー", "Scalar"), ["libis_rallocate_prec", "libis_rset_d", "libis_rallocate_clone", "libis_rmfree"]),
        (("ベクトル", "Vector"), ["libis_rvec_allocate_prec", "libis_rvec_set_dvec", "libis_rvec_copy_rvec", "libis_rvec_free"]),
        (("行列", "Matrix"), ["libis_rmat_allocate_prec", "libis_rmat_set_d", "libis_rmat_copy_rmat", "libis_rmat_free"]),
    ]
    for labels, names in roles:
        row = next((line for line in text.splitlines()
                    if any(line.startswith(f"| {label} |") for label in labels)), "")
        if re.findall(r"`(\w+)`", row) != names:
            raise ValueError(f"Wrong allocation/set/copy/release functions for {labels[1]} in {page}")
    registration = next((line for line in text.splitlines()
                         if line.startswith(("**試験の登録確認", "**Check registration"))), "")
    if re.findall(r"`(\w+)`", registration) != [
            "public_header_sync", "docs_index", "docs_generate", "docs_ai_example"]:
        raise ValueError(f"Wrong test prerequisites in {page}")
    values = re.findall(r"`(\d+, \(\d+, \d+\))`", text)
    if values != ["9007199254740993, (2, 3)"]:
        raise ValueError(f"Incorrect expected output in {page}")
    return values[0]


def check_references(page, text, code):
    symbols = set((ROOT / "cmake/public-symbols.txt").read_text(encoding="utf-8").split())
    cmake = (ROOT / "cmake/Tests.cmake").read_text(encoding="utf-8")
    tests = set(re.findall(r"add_test\(NAME\s+(\w+)", cmake))
    # Single identifiers in prose denote API entries, tests or these non-API terms.
    terms = {"bin", "clang64", "msvc", "ucrt64", "double", "static", "lda", "precision",
             "libis_", "libis_DIR", "LIBIS_DECLARE_UNIMPLEMENTED", "MPFR_RNDN", "PATH"}
    inline = set(re.findall(r"`([A-Za-z_]\w*)`", text))
    calls = set(re.findall(r"\b(\w+)\s*\(", code)) - {
        "mpfr_number_p", "mpfr_init2", "mpfr_mul", "mpfr_sub", "mpfr_abs",
        "mpfr_cmp_ui_2exp", "mpfr_clear", "main", "if", "mpfr_set_str", "mpfr_printf", "C_R", "C_I"}
    unknown = (inline - terms - tests - symbols) | (calls - symbols)
    if unknown:
        raise ValueError(f"Unknown API or test identifier in {page}: {sorted(unknown)}")
    for name in re.findall(r"`(test/[\w./-]+)`", text):
        if not (ROOT / name).is_file():
            raise ValueError(f"Missing test file in {page}: {name}")

    # Follow the documented example from its declaration to the registered driver.
    trace = next((line for line in text.splitlines() if "ctest " in line and " -R " in line), "")
    paths = re.findall(r"`((?:src|test)/[\w./-]+)`", trace)
    match = re.search(r"-R '\^(\w+)\$'", trace)
    if len(paths) != 3 or not match or match[1] not in tests or "`libis_dvec_clone`" not in trace:
        raise ValueError(f"Incomplete API trace in {page}")
    header, source, driver = paths
    if f"`{source[4:]}`" not in trace:
        raise ValueError(f"Inconsistent manifest path in {page}")
    entry = re.search(r"add_test\(NAME\s+" + match[1] + r"\s+COMMAND\s+(\w+)\)", cmake)
    if not entry or f"libis_test_driver({entry[1]} {driver})" not in cmake:
        raise ValueError(f"Wrong CTest driver in {page}")
    signature = r"\bdouble\s*\*\s*libis_dvec_clone\s*\([^;{}]*\)\s*"
    for path, pattern in [(header, signature + ";"), (source, signature + r"\{"),
                          (driver, r"\blibis_dvec_clone\s*\(")]:
        body = (ROOT / path).read_text(encoding="utf-8")
        body = re.sub(r"/\*.*?\*/|//[^\n]*", "", body, flags=re.S)
        if not re.search(pattern, body):
            raise ValueError(f"Missing libis_dvec_clone in {path} referenced by {page}")


def check_ai_guides(guides):
    manifest = (ROOT / "samples/examples.cmake").read_text(encoding="utf-8")
    match = re.search(r"set\(LIBIS_C_EXAMPLES\s+([^)]+)\)", manifest)
    if not match:
        raise ValueError("Missing LIBIS_C_EXAMPLES")
    names = match.group(1).split()
    count = len(names)
    src = ROOT / "src"
    manifest_path = src / "sources.txt"
    sources = {src / name for name in manifest_path.read_text(encoding="utf-8").splitlines()}
    folders = {p.parent for p in sources} - {src}
    versions = []
    for page in (guides / "ai.md", guides / "ai.ja.md"):
        edition = "README.md" if page.name == "ai.md" else "README.ja.md"
        readme = (ROOT / edition).read_text(encoding="utf-8").split("\n## ", 1)[0]
        if f"]({page.relative_to(ROOT).as_posix()})" not in readme:
            raise ValueError(f"Missing top-level README link to {page}")
        text = page.read_text(encoding="utf-8")
        if re.findall(r"(?m)^\*\*[^*\n]*?(\d+/\d+)", text) != [f"{count}/{count}"]:
            raise ValueError(f"Expected {count}/{count} in {page}")
        targets = []
        for link in re.findall(r"\]\(([^)]+)\)", text):
            target = (page.parent / link).resolve()
            if ROOT not in target.parents or not target.is_file():
                raise ValueError(f"Broken link in {page}: {link}")
            targets.append(target)
        if not {manifest_path, src / edition}.issubset(targets):
            raise ValueError(f"Missing source map or manifest in {page}")
        # Also check inline paths, which Markdown link checks cannot see.
        paths = set(re.findall(r"(?<![\w/-])src/[A-Za-z0-9_./-]+", text))
        mentioned = set()
        for path in paths:
            file = ROOT / path.rstrip(".")
            if path.endswith("/"):
                if file not in folders or not file.is_dir():
                    raise ValueError(f"Unknown implementation directory in {page}: {path}")
                mentioned.add(file)
            elif not file.is_file() or (file.suffix == ".c" and file not in sources):
                raise ValueError(f"Stale source path in {page}: {path}")
        if folders != mentioned:
            raise ValueError(f"Missing implementation directories in {page}: {folders - mentioned}")
        if [p for p in targets if p.suffix == ".c"] != [
                ROOT / "samples/c" / (name + ".c") for name in names]:
            raise ValueError(f"Example links differ from manifest in {page}")
        blocks = re.findall(r"```(c|cmake|sh|powershell)\n(.*?)```", text, re.S)
        if [lang for lang, _ in blocks] != ["sh", "c", "cmake", "sh", "c", "sh", "powershell", "sh"]:
            raise ValueError(f"Missing C or shell examples in {page}")
        check_commands(page, blocks)
        expected = check_roles(page, text)
        check_references(page, text, blocks[1][1] + blocks[4][1])
        normalized = [p.name if p.parent == page.parent and p.suffix == ".md"
                      else p.relative_to(ROOT).as_posix() for p in targets]
        versions.append(([n.replace(".ja.md", ".md") for n in normalized], blocks))
    if versions[0] != versions[1]:
        raise ValueError("AI guides differ in linked files or example code")
    return blocks[1][1], blocks[2][1], blocks[4][1], expected


def function_docs(folder, symbols):
    """Check definitions, since a declaration or index link can exist without prose."""
    descriptions = {}
    for xml in folder.glob("*_8c.xml"):
        for node in ET.parse(xml).iterfind('.//memberdef[@kind="function"]'):
            name = node.findtext("name")
            if name not in symbols:
                continue
            text = " ".join("".join(part.itertext()).strip()
                            for tag in ("briefdescription", "detaileddescription")
                            for part in node.findall(tag)).strip()
            if text:
                descriptions[name] = text
    missing = symbols - descriptions.keys()
    if missing:
        raise ValueError(f"Missing descriptions in {folder}: {sorted(missing)[:10]}")
    return descriptions


def generate(tree, make, doxygen):
    for pattern in (*REFERENCES, "Makefile", "docs/Makefile", "docs/doxygen/Doxyfile",
                    "docs/doxygen/check_doxygen.py", "docs/doxygen/finish.py", "docs/doxygen/catalog.py",
                    "docs/doxygen/matlab.py", "docs/doxygen/matlab.txt", "matlab/**/*.m", "matlab/**/*.c",
                    "docs/pages/index.html", "docs/guides/*.md",
                    "cmake/unavailable-symbols.txt", "cmake/public-symbols.txt",
                    "src/Makefile", "src/check_mpfr.sh", "src/compile.sh",
                    "src/README.md", "src/sources.txt", "src/**/*.[ch]", "samples/c/*.c", "samples/examples.cmake",
                    "CMakePresets.json", "cmake/public-headers.txt",
                    "lib/README.md", "samples/README.md", "test/README.md"):
        for source in ROOT.glob(pattern.replace(".md", "*.md") if "*" not in pattern else pattern):
            if source.name.startswith(".") or not source.is_file():
                continue
            target = tree / source.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    protected = tree / "docs/html"
    protected.mkdir()
    sentinel = protected / "index.html"
    sentinel.write_bytes(b"preserve")
    subprocess.run([make, "docs", f"DOXYGEN={doxygen}", f"PYTHON={sys.executable}"], cwd=tree, check=True)
    if list(protected.iterdir()) != [sentinel] or sentinel.read_bytes() != b"preserve":
        raise ValueError("Existing docs/html was modified")
    validate_output(tree)


def matlab_docs(tree, language):
    """Check group navigation, translated descriptions and actual source signatures."""
    root = tree / "build/docs"
    html = root / language
    xml = root / "xml" / language
    group = "group__matlab__api"
    if f'href="{group}.html"' not in (html / "index.html").read_text(encoding="utf-8"):
        raise ValueError(f"Missing MATLAB index in {html}")
    directory = (html / (group + ".html")).read_text(encoding="utf-8")
    expected = {p.relative_to(tree).as_posix() for p in (tree / "matlab").rglob("*")
                if p.is_file() and p.suffix in {".m", ".c"}}
    found = set()
    for entry in ET.parse(xml / (group + ".xml")).iterfind(".//innerfile"):
        ref = entry.attrib["refid"]
        node = ET.parse(xml / (ref + ".xml")).find("compounddef")
        brief = "".join(node.find("briefdescription").itertext()).strip()
        usage = node.findtext("detaileddescription//verbatim", "").strip().splitlines()
        if len(usage) < 2 or usage[0] not in expected or usage[0] in found:
            raise ValueError(f"Missing or duplicate MATLAB definition in {ref}: {usage}")
        name, signature = usage[:2]
        source = tree / name
        page = (html / (ref + ".html")).read_text(encoding="utf-8")
        if (entry.text != source.name or f'href="{ref}.html"' not in directory
                or name not in page or "libis-matlab-" in page
                or signature not in source.read_text(encoding="utf-8")):
            raise ValueError(f"Incorrect MATLAB link or signature for {name} in {language}")
        if not brief or bool(re.search(r"[\u3040-\u30ff\u4e00-\u9fff]", brief)) != (language == "ja"):
            raise ValueError(f"Incorrect {language} description for {name}: {brief}")
        if source.suffix == ".c" and source.stem.startswith("multi_"):
            detail = " ".join("".join(node.find("detaileddescription").itertext()).split())
            notes = detail.split(usage[-1])[-1]
            if source.stem == "multi_mex":
                if "deps = multi_mex('libis_dependencies')" not in usage:
                    raise ValueError(f"Missing dependency query in {ref}")
            else:
                command = source.stem[6:]
                if len(usage) != 3 or not usage[2].startswith(f"multi_mex('{command}',precision,rounding,"):
                    raise ValueError(f"Wrong MEX usage for {name}")
                dest, src = re.findall(r"\*+\s*(\w+)(?:\[\])?[,)]", signature)
                pattern = (r"借用入力 (\w+) .*結果を (\w+) に" if language == "ja" else
                           r"borrowed inputs in (?:the array )?(\w+),.*outputs in (\w+)\.")
                if re.findall(pattern, notes) != [(src, dest)]:
                    raise ValueError(f"Wrong MEX argument names for {name} in {language}")
        found.add(name)
    if not expected or found != expected:
        raise ValueError(f"Missing MATLAB documentation in {language}: {sorted(expected - found)}")


def validate_output(tree):
    """Check the complete bilingual build before publishing any HTML."""
    symbols = set((tree / "cmake/public-symbols.txt").read_text().split())
    root = tree / "build/docs"
    if (root / "index.html").read_bytes() != (tree / "docs/pages/index.html").read_bytes():
        raise ValueError("Language selector differs from Pages")
    for log in (root / "warnings-ja.log", root / "warnings-en.log"):
        warnings = log.read_text(encoding="utf-8").strip()
        if warnings:
            raise ValueError(f"Doxygen warnings in {log}:\n{warnings[:2000]}")
    japanese = function_docs(root / "xml/ja", symbols)
    english = function_docs(root / "xml/en", symbols)
    unchanged = sorted(name for name in symbols if japanese[name] == english[name])
    if unchanged:
        raise ValueError(f"Identical Japanese and English descriptions: {unchanged[:10]}")
    for directory, title, phrase in (
        ("ja", "libis 利用ガイド", "精度を指定しての新規生成"),
        ("en", "libis user guide", "Allocate a real initialized to NaN"),
    ):
        matlab_docs(tree, directory)
        html = tree / "build/docs" / directory
        index = unescape((html / "index.html").read_text(encoding="utf-8"))
        if title not in index:
            raise ValueError(f"Missing {title}")
        for inventory in ("public-symbols.txt", "unavailable-symbols.txt"):
            if (html / inventory).read_bytes() != (tree / "cmake" / inventory).read_bytes():
                raise ValueError(f"Incorrect symbol list in {title}: {inventory}")
        catalog = (html / "api-index.html").read_text(encoding="utf-8")
        if 'href="api-index.html"' not in index or set(re.findall(r'<dt id="(\w+)">', catalog)) != symbols:
            raise ValueError(f"Incomplete public index in {title}")
        for sample in sorted((tree / "samples/c").glob("*.c")):
            if sample.read_text(encoding="utf-8").strip() not in index:
                raise ValueError(f"Example differs from {sample} in {title}")
        if phrase not in (html / "rmulti_8c.html").read_text(encoding="utf-8"):
            raise ValueError(f"Incorrect function language in {title}")
        suffix = "" if directory == "en" else ".ja"
        ai = next(html.glob("md_*ai*.html")).read_text(encoding="utf-8")
        for name in ("README" + suffix + ".md", "sources.txt"):
            copy = html / "references/src" / (name + ".txt")
            if copy.read_bytes() != (tree / "src" / name).read_bytes():
                raise ValueError(f"Incorrect offline source reference: {copy}")
        guide = next(html.glob("md_*license*.html"))
        legal = guide.read_text(encoding="utf-8")
        for parent in (index, ai):
            if f'href="{guide.name}"' not in parent:
                raise ValueError(f"Missing license guide link in {title}: {guide.name}")
        for name in REFERENCES:
            name = name.replace(".md", suffix + ".md")
            link = "references/" + name + ".txt"
            if f'href="{link}"' not in legal or (html / link).read_bytes() != (tree / name).read_bytes():
                raise ValueError(f"Missing or stale license resource: {link}")
        for resource in (html / "references").rglob("*.txt"):
            link = resource.relative_to(html).as_posix()
            if f'href="{link}"' not in ai + legal:
                raise ValueError(f"Unlinked guide resource: {link}")
        audit(html, symbols)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--doxygen")
    parser.add_argument("--make", default="make")
    parser.add_argument("--extract", type=Path)
    args = parser.parse_args()
    example = check_index()
    if args.extract:
        args.extract.mkdir(parents=True, exist_ok=True)
        for name, content in zip(("main.c", "CMakeLists.txt", "solve.c", "expected.txt"), example):
            (args.extract / name).write_text(content, encoding="utf-8")
    if args.doxygen:
        with tempfile.TemporaryDirectory(prefix="libis docs ") as directory:
            generate(Path(directory), args.make, args.doxygen)

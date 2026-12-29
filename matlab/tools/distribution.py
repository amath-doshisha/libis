# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Only the libis runtime, notices, tests, samples and listed gateways may ship."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cmake/distribution"))
from delivery_policy import RUNTIME_LIST, read_matlab_list, check_runtime_coverage
from dependency_metadata import metadata, policy
from license_bundle import NAMES, verify_documents

DOCUMENTS = NAMES | {"README.md", "matlab/README.md", "matlab/DISTRIBUTION.md", "README.ja.md", "matlab/README.ja.md", "matlab/DISTRIBUTION.ja.md", "BUILD.json", "SHA256SUMS"}


def shared(doc, section='dependencies'):
    data=doc.read_text(encoding='utf-8')
    left,right=f'<!-- {section} begin -->',f'<!-- {section} end -->'
    if data.count(left)!=1 or data.count(right)!=1 or data.index(left)>data.index(right):
        raise ValueError(f'Invalid {section} section: {doc}')
    return left+data.split(left)[1].split(right)[0]+right+'\n\n'


def render_guide(root, suffix, offer, *, source_only=False, local=False, kit=False):
    doc = root/f'matlab/README{suffix}.md'
    template = (root/f'cmake/distribution/matlab{suffix}.template').read_text(encoding='utf-8')
    instructions = shared(doc,'instructions')
    environment = '<!-- environment section -->'
    gateway = '<!-- kit section -->'
    source = '<!-- source section -->'
    common = '<!-- common section -->'
    markers = [environment, source, common]
    if gateway in instructions:
        markers.insert(1, gateway)
    else:
        # A source candidate intentionally omits the private gateway section.
        plan = json.loads((root/'cmake/distribution/selection.json').read_bytes())
        if plan.get('phase') not in ('candidate','release') or plan.get('mex') != {}:
            raise ValueError(f'Missing kit section in {doc}')
    if (any(instructions.count(marker) != 1 for marker in markers)
            or sorted(markers, key=instructions.index) != markers):
        raise ValueError(f'Invalid instruction sections in {doc}')
    if kit and source_only:
        raise ValueError('Conflicting guide modes')
    if source_only or kit:
        before = instructions[:instructions.index(markers[1])]
        after = instructions[instructions.index(source):]
        if kit:
            # ZIP tests also run in source-only trees. Read the private instructions
            # from INSTALL, never from a removed section of the source guide.
            install = root/f'matlab/INSTALL{suffix}.md'
            private = shared(install, 'gateway')
            before += gateway + '\n\n' + private
        instructions = before + after
    startup = "\n    libis_setup('local','R2018a')\n"
    packaged = "\n    libis_setup\n"
    if instructions.count(startup) + instructions.count(packaged) != 1:
        raise ValueError('Expected one MATLAB startup example')
    if local or source_only:
        instructions = instructions.replace(packaged, startup)
    else:
        instructions = instructions.replace(startup, packaged)
    if kit:
        # Keep the boundaries so an already staged kit can be rendered again.
        start = instructions.index(source) + len(source)
        end = instructions.index(common, start)
        instructions = instructions[:start] + '\n\n' + instructions[end:]
        instructions = re.sub(r'^\|[^\n]*<!-- local only -->\|\n', '', instructions, flags=re.M)
        instructions = re.sub(r'<!-- local move -->.*?<!-- end local move -->\n*', '',
                              instructions, flags=re.S)
        instructions = re.sub(r'<details>\n<summary>.*?</summary>\n\n|</details>\n\n', '', instructions)
        instructions = re.sub(r'\[([^]]+)\]\(\.\./samples/matlab/project/README(?:\.ja)?\.md\)', r'\1', instructions)
    for marker, value in [('OFFER',offer),('DEPENDENCIES',shared(doc)),('INSTRUCTIONS',instructions)]:
        token = '{{'+marker+'}}'
        if template.count(token)!=1:
            raise ValueError(f'Invalid template field {marker}')
        template = template.replace(token,value)
    return template.encode()


def kit_guide(root, release, extension, suffix=''):
    return render_guide(root, suffix, f'{release} / {extension}', kit=True)


def kit_documents(root, release, extension, preview=False):
    files = {}
    for suffix in ('', '.ja'):
        guide = ('matlab/preview/README' if preview else 'matlab/INSTALL')+suffix+'.md'
        top = (root/guide).read_bytes()
        if not preview:
            top = (top.replace(b'](README.', b'](matlab/README.')
                   .replace(b'](DISTRIBUTION.', b'](matlab/DISTRIBUTION.')
                   .replace(b'](INSTALL.', b'](README.'))
        files[f'README{suffix}.md'] = top
        files[f'matlab/README{suffix}.md'] = top if preview else kit_guide(root,release,extension,suffix)
        terms = f'matlab/DISTRIBUTION{suffix}.md'
        files[terms] = (root/terms).read_bytes()
    return files


def verify_kit_docs(root, read, meta):
    legacy = meta.get("legacy_cpl_notice", False)
    if legacy and not meta.get("local_only"):
        raise ValueError("Legacy CPL kits require --local-only")
    manifest = (root / "cmake/legal.sha256").read_bytes()
    identifier = verify_documents(manifest, read, legacy=legacy)
    if meta.get("license_manifest_sha256") != identifier:
        raise ValueError("Unexpected license manifest revision")
    for name in ("matlab/DISTRIBUTION.md", "matlab/DISTRIBUTION.ja.md"):
        if read(name) != (root / name).read_bytes():
            raise ValueError(f"Mismatched MEX distribution terms: {name}")


def runtime(root):
    files = {}
    entries = read_matlab_list(root, RUNTIME_LIST)
    check_runtime_coverage(root, entries)
    for name, digest in entries.items():
        path = root / name
        if path.resolve() != path.absolute():
            raise ValueError(f"Linked MATLAB source: {name}")
        data = path.read_bytes()
        if sha256(data.replace(b"\r\n", b"\n")).hexdigest() != digest:
            raise ValueError(f"Review changed MATLAB source: {name}")
        files[name] = data
    return files


def check_gateway(path):
    if path.resolve() != path.absolute():
        raise ValueError(f"Linked gateway: {path}")
    if path.suffix == ".mexw64":
        report = subprocess.check_output(["llvm-readobj", "--coff-exports", path], text=True)
        exports = set(re.findall(r"Name: (\w+)", report))
    else:
        flags = ["-D"] if path.suffix == ".mexa64" else []
        report = subprocess.check_output(["llvm-nm", *flags, "-g", "--defined-only", path], text=True)
        exports = set(re.findall(r"\bT _?(\w+)$", report, re.M))
    if not {"mexFunction", "mexfilerequiredapiversion"} <= exports:
        raise ValueError(f"Missing MEX entry points: {path}")


def audit(archive, root):
    sources = runtime(root)
    with ZipFile(archive) as z:
        meta = json.loads(z.read("BUILD.json"))
        if meta["redistribution"] != "hold" or not meta["binaries"]:
            raise ValueError("Missing redistribution hold or MEX records")
        allowed = DOCUMENTS | sources.keys()
        for name, content in kit_documents(root,meta["release"],meta["extension"],meta["preview"]).items():
            if name not in z.namelist() or z.read(name) != content:
                raise ValueError(f"Incorrect MEX kit document: {name}")
        if meta.get("dependency_policy") != policy():
            raise ValueError("Invalid MEX dependency policy")
        for row in meta["binaries"]:
            if "direct_dependencies" not in row:
                raise ValueError("Missing MEX dependency references")
            metadata(row, audit=True)
            ext, release = meta["extension"], meta["release"]
            if ext not in ("mexmaca64", "mexmaci64", "mexa64", "mexw64") or not re.fullmatch(
                    r"R[0-9]{4}[ab]", release):
                raise ValueError("Invalid MEX platform or release")
            name = row["file"]
            if name in allowed or not re.fullmatch(
                    rf"matlab/bin/{release}/{ext}/[a-z0-9_-]+/(?:R2017b|R2018a)/multi_mex\.{ext}", name):
                raise ValueError(f"Unexpected MEX path: {name}")
            allowed.add(name)
            if sha256(z.read(name)).hexdigest() != row["sha256"]:
                raise ValueError(f"Changed MEX: {name}")
        if len(z.namelist()) != len(allowed) or set(z.namelist()) != allowed:
            raise ValueError("Unexpected or missing file in MATLAB kit")
        verify_kit_docs(root, z.read, meta)
        for name, expected in sources.items():
            if z.read(name).replace(b"\r\n", b"\n") != expected.replace(b"\r\n", b"\n"):
                raise ValueError(name)
        sums = "".join(f"{sha256(z.read(n)).hexdigest()}  {n}\n"
                       for n in sorted(allowed - {"SHA256SUMS"}))
        if z.read("SHA256SUMS") != sums.encode():
            raise ValueError("Invalid kit checksums")


def reject_embedded(gateway):
    # PE import thunks can look like local functions. Check exported definitions
    # there, and both ELF symbol tables (including hidden definitions) on Linux.
    if gateway.suffix == ".mexw64":
        report = subprocess.check_output(["llvm-readobj", "--coff-exports", gateway], text=True)
        symbols = re.findall(r"Name: (\S+)", report)
    else:
        symbols = []
        for flags in ([], ["-D"]):
            report = subprocess.check_output(["llvm-nm", *flags, "--defined-only",
                                              "--just-symbol-name", gateway], text=True)
            symbols.extend(report.split())
    for symbol in symbols:
        if re.match(r"^_*(?:gmp[zqfn]?|gmpfr|mpfr)_", symbol):
            raise ValueError(f"Embedded dependency definition: {symbol}")


def check_c_kit(root, archive, target, lib):
    """Validate the C kit itself before copying its provenance into a MEX candidate."""
    binary = lib.get("archive")
    if (lib.get("target") != target or lib.get("configuration") != "Release static"
            or lib.get("bundled_dependencies") != [] or lib.get("redistribution") != "hold"
            or binary not in ("lib/libis.a", "lib/libis.lib")
            or len(archive.namelist()) != len(set(archive.namelist()))
            or sha256(archive.read(binary)).hexdigest() != lib.get("sha256")):
        raise ValueError(f"Inconsistent C kit: {target}")
    manifest = verify_documents((root/"cmake/legal.sha256").read_bytes(),
                                lambda name: archive.read("share/doc/libis/" + name))
    if manifest != lib.get("license_manifest_sha256"):
        raise ValueError(f"Inconsistent C license manifest: {target}")


def check_abi(path, api):
    formats = {".mexw64": "COFF-x86-64", ".mexa64": "elf64-x86-64",
               ".mexmaca64": "Mach-O arm64", ".mexmaci64": "Mach-O 64-bit x86-64"}
    windows = path.suffix == ".mexw64"
    flags = ["--coff-imports"] if windows else []
    info = subprocess.check_output(["llvm-readobj", "--file-headers", *flags, path], text=True)
    if re.findall(r"^Format: (.+)$", info, re.M) != [formats[path.suffix]]:
        raise ValueError(f"Unexpected gateway architecture: {path}")
    if windows:
        imports = set(re.findall(r"Symbol: (\w+) ", info))
    else:
        flags = ["-D"] if path.suffix == ".mexa64" else []
        output = subprocess.check_output(["llvm-nm", *flags, "--undefined-only",
                                          "--just-symbol-name", path], text=True)
        imports = {symbol.lstrip("_") for symbol in output.split()}
    modern = {"mxGetComplexDoubles_800", "mexErrMsgIdAndTxt_800"}
    classic = {"mxGetPi", "mexErrMsgIdAndTxt"}
    required, other = (modern, classic) if api == "R2018a" else (classic, modern)
    if not required <= imports or other & imports:
        raise ValueError(f"Unexpected gateway API: {path} ({api})")


def check_identity(root, row, name):
    prefixes = {".mexw64": "windows/x64/", ".mexa64": "linux/x86_64/",
                ".mexmaca64": "macos/", ".mexmaci64": "macos/universal2/"}
    targets = (root/"cmake/distribution/targets.txt").read_text().splitlines()
    target = row.get("target")
    if (target not in targets or not target.startswith(prefixes[name.suffix])
            or name.parts[-3] != ("universal" if "/universal2/" in target else target.split("/")[-1])
            or row.get("api") != name.parts[-2]
            or not re.fullmatch("[0-9a-f]{40}", row.get("source", ""))
            or not re.fullmatch("[0-9a-f]{64}", row.get("library_sha256", ""))):
        raise ValueError(f"Inconsistent gateway identity: {name}")


def preflight(archive, root, reports):
    """Check the exact staged bytes before replacing an output or selecting a kit."""
    from tempfile import TemporaryDirectory
    from dependency_metadata import candidate_record
    from lgpl import mex_links

    with ZipFile(archive) as z, TemporaryDirectory() as temp:
        meta = json.loads(z.read("BUILD.json"))
        if (meta.get("scope") != "Dependency-checked candidate" or
                any(meta.get(k) is not False for k in ("preview", "local_only", "legacy_cpl_notice"))
                or meta.get("test_only", False) is not False or meta.get("bundled_dependencies", []) != []):
            raise ValueError("Expected a candidate without bundled or evaluation-only binaries")
        audit(archive, root)
        for row in meta["binaries"]:
            candidate_record(row, reports, mex=True)
            name = Path(row["file"])
            check_identity(root, row, name)
            gateway = Path(temp).resolve()/name.name
            gateway.write_bytes(z.read(row["file"]))
            check_gateway(gateway)
            check_abi(gateway, row["api"])
            if gateway.suffix in (".mexmaca64", ".mexmaci64"):
                from macos_links import inspect
                inspect(gateway)
            else:
                from native_links import inspect
                inspect(gateway, name.parts[-3])
                reject_embedded(gateway)
            if mex_links(gateway, False) != row["direct_dependencies"]:
                raise ValueError("MEX direct references differ from BUILD.json")

# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise the allowlist and negative cases without installing MATLAB."""
from hashlib import sha256
import json
import re
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "matlab/tools"))
from distribution import render_guide, kit_guide, kit_documents, audit, DOCUMENTS, runtime
from dependency_metadata import metadata, policy
from license_bundle import digest, source_documents
from lgpl import licenses


def write(path, files):
    entries = {n: data for n, data in files.items() if n != "SHA256SUMS"}
    with ZipFile(path, "w") as z:
        for name, data in entries.items():
            z.writestr(name, data)
        z.writestr("SHA256SUMS", "".join(
            f"{sha256(entries[n]).hexdigest()}  {n}\n" for n in sorted(entries)))


def reject(path, files):
    write(path, files)
    try:
        audit(path, root)
    except ValueError:
        return 1
    raise AssertionError("unexpected contents passed despite recomputed checksums")


def check_startup(text, local):
    blocks = re.findall(r'^```matlab\n(.*?)^```', text, re.M | re.S)
    startup = [block for block in blocks if 'libisRoot = ' in block]
    expected = "libis_setup('local','R2018a')" if local else 'libis_setup'
    if len(startup) != 1 or "fullfile(libisRoot,'matlab','bin')" not in startup[0]:
        raise ValueError('Missing MATLAB startup path')
    if re.findall(r'^\s*(libis_setup[^\n]*)$', startup[0], re.M) != [expected]:
        raise ValueError('Incorrect MATLAB startup mode')


def check_prerequisites():
    script = (root / 'matlab/bin/libis_build_check.m').read_text(encoding='utf-8')
    guard = 'sys.version_info[:2] < (3, 9) or sys.version_info.major != 3'
    if guard not in script.partition('verify --build-inputs')[0]:
        raise ValueError('Check Python 3.9 minimum before verifying inputs')


def check_restart(text):
    example = """root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor"""
    if text.count('```matlab\n' + example + '\n```') != 1 or 'Python 3.9+' not in text:
        raise ValueError('Check minimum Python version and independent local restart example')

def check_role(text, *, kit):
    """Check the actual user instructions, independently of the renderer."""
    common = ('libis:identity', 'libis:shadow', 'libis_unsetup', 'libis_doctor',
              'disp(trace(multi([1 2;3 4])))')
    build = ('id="build-from-source"', 'id="build-options"', 'startup.m',
             '\nlibis_build_check(opt)\n', 'master.py check --matlab',
             "\nmake('R2018a',stable,opt)\n", 'libis_install(destination)',
             'libis:destination', 'libis:local', "libis_setup('local','R2018a')")
    packaged = ('<!-- kit section -->', '<!-- gateway begin -->',
                '\nlibis_setup\nlibis_check\n', 'libis_verify', 'UNVERIFIED')
    needed = common + (packaged if kit else build)
    forbidden = (tuple(t for t in build if t != 'startup.m') +
                 ('<!-- local only -->', '<details>', 'libis_build_check', 'libis_install(')
                 if kit else packaged)
    for token in needed:
        if token not in text:
            raise ValueError(f'Missing guide content: {token!r}')
    for token in forbidden:
        if token in text:
            raise ValueError(f'Unexpected guide content: {token!r}')
    check_startup(text, not kit)
    if not kit:
        check_restart(text)
        steps = ('startup.m', '\nlibis_build_check(opt)\n', 'master.py check --matlab',
                 "\nmake('R2018a',stable,opt)\n")
        positions = [text.index(token) for token in steps]
        if positions != sorted(positions):
            raise ValueError('Rebuild precautions and checks must precede make')


def check_mutations(local, kit):
    cases = [
        (local.replace('libis_install(destination)', ''), False),
        (local.replace('\nlibis_build_check(opt)\n', '\n'), False),
        (local + '\nlibis_setup\nlibis_check\n', False),
        (local + '<!-- kit section -->', False),
        (kit.replace('libis_verify', ''), True),
        (kit.replace('\nlibis_setup\nlibis_check\n', '\n'), True),
        (kit + '\nlibis_install(destination)\n', True),
        (kit + '\n|libis:destination|fixture|', True),
    ]
    for altered, is_kit in cases:
        try:
            check_role(altered, kit=is_kit)
        except ValueError:
            continue
        raise AssertionError('Corrupt guide accepted')
    return len(cases)

def check_guides():
    check_prerequisites()
    rejected = 0
    for suffix in ('', '.ja'):
        source = (root / f'matlab/README{suffix}.md').read_text(encoding='utf-8')
        plan = json.loads((root / "cmake/distribution/selection.json").read_bytes())
        if plan['phase'] == 'candidate':
            check_role(source, kit=False)
        else:
            check_restart(source)
            check_startup(source, plan["source"] == "HEAD" or not plan["mex"])
        local = render_guide(root, suffix, 'fixture', source_only=True, local=True).decode()
        check_role(local, kit=False)
        kit = kit_guide(root, 'R2026b', 'mexa64', suffix)
        check_role(kit.decode(), kit=True)
        rejected += check_mutations(local, kit.decode())
        with TemporaryDirectory() as folder:
            staged = Path(folder)
            (staged / 'matlab').mkdir()
            (staged / 'cmake/distribution').mkdir(parents=True)
            template = Path(f'cmake/distribution/matlab{suffix}.template')
            install = Path(f'matlab/INSTALL{suffix}.md')
            (staged / install).write_bytes((root / install).read_bytes())
            (staged / template).write_bytes((root / template).read_bytes())
            (staged / f'matlab/README{suffix}.md').write_bytes(kit)
            if kit_guide(staged, 'R2026b', 'mexa64', suffix) != kit:
                raise ValueError('Repeated kit guide rendering changed startup')
        # The top-level instructions include separate source and userpath examples.
        top = (root / f'README{suffix}.md').read_text(encoding='utf-8')
        if plan['source'] == 'HEAD':
            blocks = re.findall(r'^% libis begin\n(.*?)^% libis end', top, re.M | re.S)
            paths = ["'/absolute/path/to/libis'", "fullfile(userpath,'libis')"]
            if len(blocks) != len(paths):
                raise ValueError('Expected source and runtime copy startup blocks')
            for block, path in zip(blocks, paths):
                if block.splitlines() != [f'libisRoot = {path};',
                        "addpath(fullfile(libisRoot,'matlab','bin'))",
                        "libis_setup('local','R2018a');", 'clear libisRoot']:
                    raise ValueError(f'Wrong MATLAB startup example for {path}')

    print(f"Source and ZIP guides OK, {rejected} corrupt guides rejected")


if __name__ == "__main__":
    check_guides()
    rejections = 0
    files = runtime(root)
    files.update({name: b"fixture" for name in DOCUMENTS})
    files.update(source_documents(lambda n: (root/n).read_bytes()))
    files.update(kit_documents(root,"R2026b","mexa64"))
    # File hashes alone do not check that both editions carry the version notice.
    licenses(lambda name: files['licenses/' + name])
    gateway = "matlab/bin/R2026b/mexa64/clang/R2018a/multi_mex.mexa64"
    files[gateway] = b"fixture"
    meta = dict(release="R2026b", extension="mexa64", preview=False, redistribution="hold",
                license_manifest_sha256=digest((root / "cmake/legal.sha256").read_bytes()),
                binaries=[dict(file=gateway, sha256=sha256(files[gateway]).hexdigest())])
    row = meta["binaries"][0]
    meta["dependency_policy"] = policy()
    row.update(GMP="6.3.0", MPFR="4.2.2", direct_dependencies={
        "gmp":["libgmp.so.10"], "mpfr":["libmpfr.so.6"]})
    row["dependency_details"] = metadata(row)
    files["BUILD.json"] = json.dumps(meta).encode()
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "kit.zip"
        write(path, files)
        audit(path, root)
        for name in ("mex.h", "matrix.h", "extern/version/c_mexapi_version.c",
                     "libmx.dll", "libmex.dylib", "libmx.so", "MATLABRuntime.zip",
                     "matlab/@multi/unlisted.m", "matlab/multi_mex.mexw64",
                     "../outside", "matlab/@multi/multi.m", gateway):
            rejections += reject(path, {**files, name: b"changed"})
        rejections += reject(path, {n: v for n, v in files.items() if n != "matlab/DISTRIBUTION.md"})
        # Rebuild the checksum table after removing only the scope limitation.
        for name in ("NOTICE.md", "THIRD-PARTY.md", "README.md", "matlab/README.md", "matlab/DISTRIBUTION.md"):
            for term, name in (("MathWorks 提供物には適用されません。", name.replace(".md", ".ja.md")),
                               ("does not cover MathWorks materials.", name)):
                original = files[name]
                if original.count(term.encode()) != 1:
                    raise AssertionError((name, term))
                rejections += reject(path, {**files, name: original.replace(term.encode(), b"")})
        for name in ("LICENSE", "THIRD-PARTY.md", "THIRD-PARTY.txt", "matlab/README.md", "matlab/DISTRIBUTION.md"):
            rejections += reject(path, {**files, name: b"changed"})
        rejections += reject(path, {**files, "BUILD.json": json.dumps(dict(meta, legacy_cpl_notice=True)).encode()})
        for field in ("dependency_policy", "dependency_details"):
            subject = meta if field in meta else row
            saved = subject.pop(field)
            rejections += reject(path, {**files, "BUILD.json": json.dumps(meta).encode()})
            subject[field] = saved
        for name in ("GMP", "MPFR"):
            row["dependency_details"][name]["replaceability_verified"] = True
            rejections += reject(path, {**files, "BUILD.json": json.dumps(meta).encode()})
            row["dependency_details"] = metadata(row)
        meta["redistribution"] = "approved"
        rejections += reject(path, {**files, "BUILD.json": json.dumps(meta).encode()})
    print(f"Allowlist and {rejections} rejection cases passed")
    for argument in sys.argv[1:]:
        audit(Path(argument), root)
        print(argument, "OK")

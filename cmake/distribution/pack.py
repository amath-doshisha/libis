# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Assemble a new local candidate directory from staged installs or verified ZIPs."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from dependency_metadata import metadata, policy
from lgpl import external_archive
from license_bundle import source_documents, verify_documents
from mt_notice import check_mt_notice

ROOT = Path(__file__).resolve().parents[2]
GUIDES = ("INSTALL.md", "INSTALL.ja.md", "client/main.c", "client/CMakeLists.txt",
          "client/check.cmake", "client/diagnose.c", "client/kit.h.in")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sums(files):
    return "".join(f"{sha(data)}  {name}\n" for name, data in sorted(files.items())).encode()


def git(*args):
    return subprocess.check_output(["git", "-c", "core.autocrlf=false", *args], cwd=ROOT)


def read_stage(path):
    if path.is_dir():
        files = {p.relative_to(path).as_posix(): p.read_bytes()
                 for p in path.rglob("*") if p.is_file() and not p.is_symlink()}
    else:
        with ZipFile(path) as z:
            files = {name: z.read(name) for name in z.namelist()}
            require(len(files) == len(z.namelist()), f"duplicate entry in {path}")
        require(files.pop("SHA256SUMS") == sums(files), f"internal checksums: {path}")
    return files


def changes(source, revision):
    return git("diff", "--name-only", source, revision, "--", "src/*.c", "src/*.h",
               "src/sources.txt", "cmake/public-symbols.txt", "cmake/public-headers.txt", "cmake/private-headers.txt",
               "cmake/Files.cmake", "cmake/msvc", "CMakeLists.txt").decode().splitlines()


def check_members(report, sources, formats):
    # Inspect each slice independently, including CMake's .c.obj COFF names.
    members = {fmt: [] for fmt in formats}
    for member, fmt in re.findall(r"^File: .*?\((.+)\)\nFormat: (.+)$", report, re.M):
        leaf = member.replace(chr(92), "/").split("/")[-1]
        members[fmt].append(re.sub(r"\.(?:obj|o)$", "", leaf))
    expected = sorted(Path(s).name for s in sources)
    for fmt, actual in members.items():
        require(sorted(actual) == expected, f"{fmt}: unexpected or missing objects: "
                f"{sorted(set(expected) ^ set(actual))[:8]}")


def inspect_binary(data, target, src):
    formats = {
        "macos/arm64": ["Mach-O arm64"],
        "macos/universal2": ["Mach-O arm64", "Mach-O 64-bit x86-64"],
        "windows/x64": ["COFF-x86-64"],
        "linux/aarch64": ["elf64-littleaarch64"],
        "linux/x86_64": ["elf64-x86-64"],
    }
    expected = formats[target.rsplit("/", 1)[0]]
    count = len(src["src/sources.txt"].decode().splitlines())
    symbols = set(src["cmake/public-symbols.txt"].decode().split())
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp)/"libis.a"
        file.write_bytes(data)
        report = subprocess.check_output(["llvm-readobj", "--file-headers", file], text=True)
        found = re.findall(r"^Format: (.+)$", report, re.M)
        require(sorted(found) == sorted(expected * count),
                f"{target}: expected {count} objects per {expected}, got {len(found)} {set(found)}")
        check_members(report, src["src/sources.txt"].decode().splitlines(), expected)
        for fmt in expected:
            cmd = ["llvm-nm", "--defined-only", "--extern-only"]
            if fmt.startswith("Mach-O"):
                cmd.append("--arch=" + ("arm64" if fmt.endswith("arm64") else "x86_64"))
            # Inspect local definitions too, while keeping the public API check external-only.
            local = subprocess.check_output([arg for arg in cmd if arg != "--extern-only"] + [file],
                                            text=True)
            # Stripped members must not silently pass on other members' symbols.
            sections = re.split(r"^.+:$", local, flags=re.M)[1:]
            require(len(sections) == count, f"{target} {fmt}: incomplete symbol tables")
            for section in sections:
                external_archive(line.split()[-1] for line in section.splitlines() if line.strip())
            table = subprocess.check_output(cmd+[file], text=True)
            names = {line.split()[-1] for line in table.splitlines() if line.strip()}
            if fmt.startswith("Mach-O"):
                names = {name[1:] for name in names if name.startswith("_")}
            external_archive(names)
            missing = symbols - names
            require(not missing, f"{target} {fmt}: missing {len(missing)}: {sorted(missing)[:8]}")
            print(target, fmt, count, "objects", len(symbols), "symbols OK")


def validate_config(data, binary):
    cfg = "lib/cmake/libis/"
    required = {"libisConfig.cmake": "libisTargets.cmake",
                "Dependencies.cmake": "libis_dependency(GMP)",
                "libisTargets.cmake": "add_library(libis::libis STATIC IMPORTED)",
                "libisTargets-release.cmake": 'IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/'+binary+'"'}
    for name, token in required.items():
        require(token.encode() in data.get(cfg+name, b""), f"invalid {cfg}{name}: missing {token}")


def check_private_paths(name, raw):
    normalized = raw.replace(b"\\", b"/").lower()
    require(not any(v in normalized for v in (b"/users/", b"chatgpt/", b"private/ex/", b"/tmp/libis-")), name)


def package_indexes(folder, rows, *, release=False):
    for suffix, title, switch, columns in (
            ("", "C kits (local evaluation)", "[日本語版](PACKAGES.ja.md)", rows[4]),
            (".ja", "C 静的版（検証用）", "[English](PACKAGES.md)", "|対象|ZIP|作成元|コンパイラ|")):
        if release:
            title = "C 静的版" if suffix else "C kits"
        body = rows[5:]
        if suffix:
            body = [line.replace("C binaries not supplied. Use [III](../cmake/distribution/MASTER.md).",
                                 "C 静的版は未提供です。[方式 III](../cmake/distribution/MASTER.ja.md) を使用してください。")
                    for line in body]
        lines = ["# " + title, "", switch, "", rows[2], "", columns, *body]
        (folder/f"PACKAGES{suffix}.md").write_bytes(("\n".join(lines)+"\n").encode())


def assemble(files, src, revision, target, reports=None, *, audit=False):
    for name in ("NOTICE.md", "src/mt19937ar.c", "src/mt19937ar.h"):
        check_mt_notice(src[name], name)
    docs = "share/doc/libis/"
    legal = source_documents(src.__getitem__)
    manifest_id = verify_documents(src["cmake/legal.sha256"], lambda name: files[docs + name])
    info = json.loads(files["BUILD.json"])
    require(info["target"] == target, f"wrong target: {target}")
    require(re.fullmatch("[0-9a-f]{40}", info["source"]), "invalid binary revision")
    require(info["configuration"] == "Release static", "expected Release static")
    binary = info["archive"]
    require(binary in ("lib/libis.a", "lib/libis.lib") and
            sha(files[binary]) == info["sha256"], f"wrong archive: {target}")
    inspect_binary(files[binary], target, src)
    validate_config(files, binary)
    cfg = "lib/cmake/libis/"
    sample = "share/libis/samples/"
    keep = [binary, cfg+"libisTargets.cmake", cfg+"libisTargets-release.cmake"]
    if "lib/pkgconfig/libis.pc" in files:
        keep.append("lib/pkgconfig/libis.pc")
    data = {name: files[name] for name in keep}
    if info.get("bundled_dependencies") != []:
        raise ValueError("Expected external GMP and MPFR")
    info["license_manifest_sha256"] = manifest_id
    info["redistribution"] = "hold"
    data.update({docs + name: content for name, content in legal.items()})
    require("direct_dependencies" not in info, "unexpected MEX records in C archive")
    info["dependency_policy"] = policy()
    info["dependency_details"] = metadata(info, reports, audit=audit)
    for name in src["cmake/public-headers.txt"].decode().splitlines():
        raw = src["src/"+name]
        require(raw == files["include/"+name].replace(b"\r\n", b"\n"), name)
        data["include/"+name] = raw
    for name in ("Dependencies.cmake", "libisConfig.cmake"):
        data[cfg+name] = src["cmake/"+name]
    for name, content in src.items():
        if name in ("samples/CMakeLists.txt", "samples/examples.cmake", "samples/README.md", "samples/README.ja.md") or (
                name.startswith("samples/c/") and name.endswith(".c")):
            data[sample+name[8:]] = content
    data["regression/CMakeLists.txt"] = src["cmake/distribution/regression/CMakeLists.txt"]
    for name, content in src.items():
        if name.startswith("test/numerical/") and name.endswith(".c"):
            data["regression/"+name[5:]] = content
    for name in GUIDES:
        data[name] = src["cmake/distribution/"+name]
        if name.startswith("INSTALL."):
            data[name] = (data[name].replace(b"](../licenses/", b"](share/doc/libis/licenses/")
                          .replace(b"](../../", b"](share/doc/libis/")
                          .replace(b"`BUILD.json`", b"[BUILD.json](BUILD.json)", 1))
    info["package_revision"] = revision
    if target == "macos/universal2/appleclang" and "arm64 で85件" in info["verification"]:
        info["verification"] = info["verification"].replace(
            "85件", "初回85件、文書試験を含む追加検証で86件")
    data["BUILD.json"] = (json.dumps(info, ensure_ascii=False, indent=2)+"\n").encode()
    for suffix, switch, install, notice, components, hold in (
            ("", "[日本語版](README.ja.md)", "Installation", "Notices", "Components",
             "Original libis code and documentation are licensed under the MIT License. External distribution is on hold."),
            (".ja", "[English](README.md)", "導入手順", "告知", "第三者一覧",
             "libis の独自部分には MIT License を適用します。外部配布は保留中です。")):
        data[f"README{suffix}.md"] = (
            f"# libis — {target}\n\n{switch} · [{install}](INSTALL{suffix}.md)\n\n{hold}\n\n"
            f"[{notice}]({docs}NOTICE{suffix}.md) · [LICENSE]({docs}LICENSE) · "
            f"[{components}]({docs}THIRD-PARTY{suffix}.md) · [THIRD-PARTY.txt]({docs}THIRD-PARTY.txt)\n\n"
            f"[GMP and MPFR: GNU LGPL v3]({docs}licenses/README{suffix}.md)\n\n"
            f"Binary {info['source']} · Package {revision}\n\n"
            f"{info['compiler']} · GMP {info['GMP']} · MPFR {info['MPFR']}\n\n"
            f"{info['verification']}\n").encode()
    for name, raw in data.items():
        check_private_paths(name, raw)
    validate_config(data, binary)
    data["SHA256SUMS"] = sums(data)
    return data, info


def source_files(revision):
    with ZipFile(io.BytesIO(git("archive", "--format=zip", revision, "src", "cmake",
                                "LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md", "THIRD-PARTY.md", "samples", "test/numerical"))) as z:
        return {n: z.read(n) for n in z.namelist() if not n.endswith("/")}


def preflight(archive, src, revision, target, reports):
    """Rebuild the allowlist and recheck actual archive members and symbols."""
    from dependency_metadata import candidate_record
    files = read_stage(archive)
    info = json.loads(files["BUILD.json"])
    require(info["source"] == revision, "unmatched C binary revision")
    candidate_record(info, reports, mex=False)
    expected, _ = assemble(files, src, revision, target, audit=True)
    del expected["SHA256SUMS"]
    require(files == expected, "unexpected C kit file or metadata")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--targets", nargs="+")
    parser.add_argument("--reports", type=Path, help="trusted local replacement reports by SHA-256")
    args = parser.parse_args()
    revision = git("rev-parse", "--verify", args.revision+"^{commit}").decode().strip()
    src = source_files(revision)
    known = src["cmake/distribution/targets.txt"].decode().splitlines()
    wanted = args.targets or known
    require(wanted and len(set(wanted)) == len(wanted) and set(wanted) <= set(known),
            "empty, unknown or duplicate targets")
    inputs = {}
    for path in sorted(args.inputs.glob("*.zip")) + [
            args.inputs/t for t in wanted if (args.inputs/t).is_dir()]:
        files = read_stage(path)
        target = json.loads(files["BUILD.json"])["target"]
        require(target in known and target not in inputs, f"unknown or duplicate target: {target}")
        inputs[target] = files
    require(set(wanted) <= inputs.keys(), f"missing targets: {set(wanted)-inputs.keys()}")
    stale = []
    for target in wanted:
        source = json.loads(inputs[target]["BUILD.json"])["source"]
        require(re.fullmatch("[0-9a-f]{40}", source), "invalid binary revision")
        changed = changes(source, revision)
        if changed:
            stale.append(f"{target} {source[:8]}: {', '.join(changed)}")
    if stale:
        raise SystemExit("Rebuild required: implementation, API or build inputs changed.\n" +
                         "\n".join(stale) + "\nOn each matching build host run:\n"
                         f"git worktree add --detach <new-source> {revision}\n"
                         "cmake -S <new-source> -B <new-build> -DCMAKE_BUILD_TYPE=Release "
                         "-DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF\n"
                         "cmake --build <new-build> --config Release\n"
                         "cmake --install <new-build> --config Release --prefix <stage>/<target>\n"
                         "Refresh BUILD.json and retry with --inputs <stage>.")
    dest = args.output.resolve()
    require(not dest.exists(), "choose a new output directory")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp)
        (out/"dist").mkdir()
        external = {}
        rows = ["# libis · Local evaluation only / 外部配布保留", "", f"Package {revision}", "",
                "|Target|ZIP|Binary revision|Compiler|", "|---|---|---|---|"]
        for target in wanted:
            data, info = assemble(inputs[target], src, revision, target, args.reports)
            archive = target+"/"+Path(info["archive"]).name
            (out/archive).parent.mkdir(parents=True)
            external[archive] = data[info["archive"]]
            (out/archive).write_bytes(external[archive])
            name = f"dist/libis-src{info['source'][:8]}-pkg{revision[:8]}-{target.replace('/', '-')}.zip"
            with ZipFile(out/name, "w") as z:
                for file, raw in sorted(data.items()):
                    entry = ZipInfo(file)
                    entry.create_system = 3
                    entry.external_attr = 0o100644 << 16
                    z.writestr(entry, raw, compress_type=ZIP_DEFLATED)
            external[name] = (out/name).read_bytes()
            del data["SHA256SUMS"]
            require(read_stage(out/name) == data, name)
            rows.append(f"|[{target}]({archive})|[ZIP]({name})|{info['source'][:8]}|{info['compiler']}|")
            print(target, sha(external[name]))
        (out/"SHA256SUMS").write_bytes(sums(external))
        package_indexes(out, rows)
        out.rename(dest)


if __name__ == "__main__":
    main()


def reviewed_zip(path, row):
    """Convert a preflighted evaluation kit in the new output tree only."""
    data = read_stage(path)
    info = json.loads(data['BUILD.json'])
    require(info['redistribution']=='hold' and info['sha256']==row['archive_sha256']
            and info['target']==row['target'], 'wrong review input')
    details=info['dependency_details']
    require(row['status']=='passed' and details['evidence'] and
            all(details[n]['replaceability_verified'] is True for n in ('GMP','MPFR')),
            'missing replacement evidence')
    summary=dict(status=row['status'], **row['tests'], dependency_replacement='passed')
    old_note=info['verification'].encode()
    info['verification']=summary
    info['redistribution']='reviewed'
    data['BUILD.json']=(json.dumps(info, ensure_ascii=False, indent=2)+'\n').encode()
    for suffix, old, new in (
            ('', 'External distribution is on hold.', 'See the included notices for third-party terms.'),
            ('.ja', '外部配布は保留中です。', '第三者の条件は同梱の告知を参照してください。')):
        name='README'+suffix+'.md'
        require(data[name].count(old.encode())==1, name)
        note=('検証結果は [BUILD.json](BUILD.json) の verification を参照してください。'
              if suffix else 'See verification in [BUILD.json](BUILD.json) for test results.')
        require(data[name].endswith(old_note+b'\n'), name)
        data[name]=data[name].replace(old.encode(),new.encode()).removesuffix(old_note+b'\n') + note.encode()+b'\n'
    data['SHA256SUMS']=sums(data)
    with ZipFile(path,'w') as output:
        for name,raw in sorted(data.items()):
            output.writestr(ZipInfo(name),raw,compress_type=ZIP_DEFLATED)
    return dict(row, verification=summary, redistribution='reviewed', zip_sha256=sha(path.read_bytes()))

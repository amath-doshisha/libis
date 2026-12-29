# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Bundle saved MEX files and matching MATLAB runtime for local checks."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
import argparse
import json
import re
import sys
from tempfile import TemporaryDirectory
from distribution import kit_documents, audit, preflight, check_c_kit, check_gateway, runtime

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "cmake/distribution"))
from license_bundle import digest
from dependency_metadata import metadata, policy
from lgpl import licenses, mex_links
from mt_notice import add_kit_notices, check_mt_notice

matlab = root / "matlab"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("release")
parser.add_argument("extension")
parser.add_argument("--preview", action="store_true",
                    help="package experimental binaries without claiming MATLAB validation")
parser.add_argument("--local-only", action="store_true",
                    help="allow unresolved/static dependencies in an isolated test ZIP")
parser.add_argument("--reports", type=Path, help="trusted local replacement reports by SHA-256")
args = parser.parse_args()
if not re.fullmatch(r"R[0-9]{4}[ab]", args.release) or not re.fullmatch(r"mex[a-z0-9]+", args.extension):
    parser.error("Expected e.g. R2026b mexmaca64")
base = matlab / ("preview" if args.preview else "bin") / args.release / args.extension
files = licenses(lambda n: (root / "cmake/licenses" / n).read_bytes())
files.update(runtime(root))
files.update(kit_documents(root,args.release,args.extension,args.preview))
for name in ("LICENSE", "THIRD-PARTY.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md", "NOTICE.md", "matlab/DISTRIBUTION.md"):
    files[name] = (root / name).read_bytes()
kits = json.loads((root / "lib/TESTS.json").read_text())["targets"]
records = []
for path in sorted(base.glob("*/*/multi_mex." + args.extension)):
    variant, api = path.relative_to(base).parts[:2]
    os_name = {"mexmaca64":"macos", "mexmaci64":"macos", "mexw64":"windows", "mexa64":"linux"}[args.extension]
    matches = [t for t in kits if t.startswith(os_name + "/") and
               ("universal" if "universal2" in t else t.split("/")[-1]) == variant]
    if os_name == "linux":
        matches = [t for t in matches if "x86_64" in t]
    if len(matches) != 1 or api not in ("R2017b", "R2018a"):
        raise SystemExit(f"Unknown target {path}")
    target = matches[0]
    check_gateway(path)
    if path.suffix in (".mexmaca64", ".mexmaci64") and not args.local_only:
        from macos_links import inspect
        inspect(path)
    if path.suffix in (".mexw64", ".mexa64") and not args.local_only:
        from native_links import inspect
        inspect(path, variant)
    data = path.read_bytes()
    if any(s in data for s in (b"/Users/", b"ChatGPT/", b"private/ex/")):
        raise SystemExit("Private path in binary")
    name = (Path("matlab/bin") / args.release / args.extension / path.relative_to(base)).as_posix()
    links = mex_links(path, args.local_only)
    files[name] = data
    meta = kits[target]
    kit = next((root/"lib/dist").glob("*-"+target.replace("/","-")+".zip"))
    if sha256(kit.read_bytes()).hexdigest() != meta["zip_sha256"]:
        raise SystemExit(f"Stale kit {kit}")
    with ZipFile(kit) as z:
        lib = json.loads(z.read("BUILD.json"))
        if not (args.local_only or args.preview):
            check_c_kit(root, z, target, lib)
        add_kit_notices(files, z.read("share/doc/libis/THIRD-PARTY.txt"), kit)
    if sha256((root / "lib" / target / Path(lib["archive"]).name).read_bytes()).hexdigest() != lib["sha256"]:
        raise SystemExit(f"Static library mismatch: {target}")
    records.append(dict(file=name, direct_dependencies=links, api=api, target=target, sha256=sha256(data).hexdigest(),
                        library_sha256=lib["sha256"], source=lib["source"], GMP=lib["GMP"], MPFR=lib["MPFR"]))
    records[-1]["dependency_details"] = metadata(records[-1], args.reports)
check_mt_notice(files["NOTICE.md"], "NOTICE.md")
if not records:
    raise SystemExit("No matching MEX files")
files["BUILD.json"] = (json.dumps(dict(release=args.release, extension=args.extension,
    scope="Experimental, NOT tested in MATLAB" if args.preview else
          "Local evaluation only" if args.local_only else "Dependency-checked candidate",
    dependency_policy=policy(),
    redistribution="hold", preview=args.preview,
    license_manifest_sha256=digest((root / "cmake/legal.sha256").read_bytes()),
    legacy_cpl_notice=b"Common Public License" in files["THIRD-PARTY.txt"],
    local_only=args.local_only, binaries=records), indent=2)+"\n").encode()
files["SHA256SUMS"] = "".join(f"{sha256(data).hexdigest()}  {name}\n" for name,data in sorted(files.items())).encode()
dest = matlab / "dist"
if args.preview:
    dest = dest / "preview"
if args.local_only:
    dest = dest / "local"
dest.mkdir(exist_ok=True, parents=True)
suffix = "-UNVERIFIED" if args.preview else ""
if args.local_only:
    suffix += "-LOCAL-ONLY"
archive = dest / f"libis-matlab-{args.release}-{args.extension}{suffix}.zip"
with TemporaryDirectory(dir=dest) as tmp:
    candidate = Path(tmp) / archive.name
    with ZipFile(candidate, "w", ZIP_DEFLATED) as z:
        for name, data in sorted(files.items()):
            z.writestr(name, data)
    if args.local_only or args.preview:
        audit(candidate, root)
    else:
        preflight(candidate, root, args.reports)
    candidate.replace(archive)
archive.with_suffix(".sha256").write_text(f"{sha256(archive.read_bytes()).hexdigest()}  {archive.name}\n")
print(archive, len(records), 'MEX files')

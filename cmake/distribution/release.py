# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Build and test a native local candidate, or select a previously tested one."""
import argparse
import shutil
from contextlib import nullcontext
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from selftest import diagnostic_workspace
from zipfile import ZipFile

from dependency_metadata import metadata, policy
from pack import ROOT, git, require, sha

HERE = Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def run(*cmd):
    subprocess.run(list(map(str, cmd)), check=True)


def verify(kit, manifest):
    run(sys.executable, ROOT/"test/package/verify_kit.py", kit, manifest)


def select(folder):
    report = json.loads((folder/"report.json").read_bytes())
    require(report["status"] == "passed", "candidate did not pass")
    manifest = folder/"SHA256SUMS"
    require(report["manifest"] == sha(manifest.read_bytes()), "manifest changed")
    verify(folder/"kit", manifest)
    with tempfile.NamedTemporaryFile(dir=folder.parent, delete=False, mode="w") as f:
        f.write(folder.name + "\n")
    Path(f.name).replace(folder.parent/"CURRENT")


def check_build_root(data, root):
    normalized = data.replace(b"\\", b"/").lower()
    prefix = root.as_posix().rstrip("/") + "/"
    for encoding in ("utf-8", "utf-16-le"):
        require(prefix.encode(encoding).lower() not in normalized,
                "static archive embeds the temporary build path")


def build_workspace(path):
    if path is None:
        return diagnostic_workspace()
    # The caller owns this new directory even if compilation fails.
    path.mkdir(parents=True, exist_ok=False)
    return nullcontext(path)


def build(args, folder, report):
    target = args.target
    rev = git("rev-parse", "--verify", args.revision+"^{commit}").decode().strip()
    report.update(source=rev, target=target, tests={}, scope="local native only")
    with build_workspace(args.keep_work) as temp:
        work = Path(temp).resolve()
        source = work/"source"
        stage = work/"stage"/target
        with ZipFile(io.BytesIO(git("archive", "--format=zip", rev, "CMakeLists.txt",
                                    "cmake", "src", "samples", "test", "LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md", "THIRD-PARTY.md"))) as z:
            z.extractall(source)

        def compile_project(src, dest, *options, probe=False):
            run("cmake", "-S", src, "-B", dest, *args.cmake_arg,
                "-DCMAKE_PROJECT_INCLUDE="+(HERE/"Toolchain.cmake").as_posix(), "-DLIBIS_EXPECTED="+target,
                "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_SHARED_LIBS=OFF", *options)
            run("cmake", "--build", dest, "--config", "Release", "--parallel", "4",
                *(["--target", "dependency_probe"] if probe else []))

        b = work/"build"
        options = ["-DLIBIS_PACKAGE_ROOT="+work.as_posix()]
        if args.modified:
            options.extend(["-DBUILD_TESTING=ON", "-DLIBIS_TEST_REPLACEMENT=ON",
                            "-DLIBIS_DEPENDENCY_LINKAGE=SHARED",
                            "-DLIBIS_MODIFIED_GMP="+str(args.modified[0].resolve()),
                            "-DLIBIS_MODIFIED_MPFR="+str(args.modified[1].resolve())])
        else:
            options.append("-DBUILD_TESTING=OFF")
        compile_project(source, b, *options, probe=bool(args.modified))
        if args.modified:
            run("ctest", "--test-dir", b, "-C", "Release", "--no-tests=error",
                "--output-on-failure", "-R", "^dependency_replacement$")
            # Keep the report tied to this exact archive, outside the kit.
            proof, = (b/"replacement-reports").glob("*.json")
            args.reports.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(proof, args.reports/proof.name)
        run("cmake", "--install", b, "--config", "Release", "--prefix", stage)
        # Keep host-specific build flags in the local report, outside the kit.
        cache = (b/"CMakeCache.txt").read_text(encoding="utf-8",errors="replace").splitlines()
        report["toolchain"] = dict(
            cmake=subprocess.check_output(["cmake","--version"],text=True).splitlines()[0],
            configuration={line.split(":",1)[0]:line.split("=",1)[1] for line in cache
                if re.match(r"^CMAKE_(GENERATOR|C_FLAGS|C_FLAGS_RELEASE|OSX_ARCHITECTURES|OSX_DEPLOYMENT_TARGET):",line)},
            headers={name:sha((stage/"include"/name).read_bytes()) for name in
                     (source/"cmake/public-headers.txt").read_text().splitlines()})
        compiler = next((b/"CMakeFiles").glob("*/CMakeCCompiler.cmake")).read_text()
        def get(key):
            return re.search(r'set\(CMAKE_C_COMPILER_'+key+r' "([^"]+)"', compiler)[1]
        expected = {"appleclang": "AppleClang", "llvm": "Clang", "clang": "Clang",
                    "gcc": "GNU", "ucrt64": "GNU", "clang64": "Clang",
                    "clang-cl": "Clang", "msvc": "MSVC"}
        require(get("ID") == expected[target.split("/")[-1]], "wrong compiler for target")
        binary, = (stage/"lib").glob("libis.[al]*")
        require((binary.suffix == ".lib") == target.endswith(("/msvc", "/clang-cl")),
                "wrong archive type for target")
        if args.modified:
            # macOS install may run ranlib again. Ship the exact tested build output.
            tested = Path(json.loads(proof.read_bytes())["libis"]["path"]).resolve()
            require(b.resolve() in tested.parents and tested.name == binary.name and
                    sha(tested.read_bytes()) == proof.stem, "changed probe archive")
            shutil.copyfile(tested, binary)
        check_build_root(binary.read_bytes(), work)
        meta = dict(source=rev, target=target, compiler=get("ID")+" "+get("VERSION"),
                    configuration="Release static", GMP=args.gmp, MPFR=args.mpfr,
                    archive=binary.relative_to(stage).as_posix(), sha256=sha(binary.read_bytes()),
                    bundled_dependencies=[], verification="Local evaluation kit")
        meta["dependency_policy"] = policy()
        meta["dependency_details"] = metadata(meta, args.reports)
        if args.modified:
            require(meta["dependency_details"]["evidence"], "no matching replacement report")
        write(stage/"BUILD.json", meta)
        kit = folder/"kit"
        run(sys.executable, HERE/"pack.py", "--inputs", stage.parents[2], "--revision",
            rev, "--output", kit, "--targets", target,
            *(["--reports", args.reports] if args.reports else []))
        manifest = folder/"SHA256SUMS"
        manifest.write_bytes((kit/"SHA256SUMS").read_bytes())
        report.update(manifest=sha(manifest.read_bytes()), build=meta)
        verify(kit, manifest)
        archive, = (kit/"dist").glob("*.zip")
        prefix = work/"installed kit"
        with ZipFile(archive) as z:
            z.extractall(prefix)
        for path, minimum in (("share/libis/samples", 7), ("client", 2), ("regression", 17)):
            dest = work/Path(path).name
            compile_project(prefix/path, dest, "-DCMAKE_PREFIX_PATH="+str(prefix),
                            "-Dlibis_DIR="+str(prefix/"lib/cmake/libis"))
            output = subprocess.check_output(["ctest", "--test-dir", dest, "-C", "Release",
                                              "--no-tests=error", "-V"], text=True)
            print(output)
            count = int(re.search(r"100% tests passed(?:, 0 tests failed)? out of (\d+)", output)[1])
            require(count >= minimum and "***Skipped" not in output, path)
            report["tests"][path] = count
            if path == "client":
                for lib in ("GMP", "MPFR"):
                    require(lib+" header "+meta[lib]+" runtime "+meta[lib]+" " in output,
                            lib+" version mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["build", "select"])
    parser.add_argument("store", type=Path)
    parser.add_argument("name")
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--target", choices=(HERE/"targets.txt").read_text().splitlines())
    parser.add_argument("--keep-work", type=Path,
                        help="retain build intermediates in a new private directory")
    parser.add_argument("--reports", type=Path)
    parser.add_argument("--modified", nargs=2, type=Path, metavar=("GMP", "MPFR"),
                        help="test compatible replacements against the built archive")
    parser.add_argument("--gmp")
    parser.add_argument("--mpfr")
    parser.add_argument("--cmake-arg", action="append", default=[])
    args = parser.parse_args()
    if args.modified:
        require(args.action == "build" and args.reports, "use build --reports with --modified")
    require(re.fullmatch("[a-zA-Z0-9][a-zA-Z0-9._-]*", args.name)
            and args.name.upper() != "CURRENT", "invalid name")
    folder = args.store.resolve()/args.name
    if args.keep_work is not None:
        work = args.keep_work.resolve()
        require(args.action == "build" and work != folder and folder not in work.parents
                and work not in folder.parents, "use a separate build directory")
    if args.action == "select":
        return select(folder)
    require(args.target and args.gmp and args.mpfr, "need --target --gmp --mpfr")
    folder.mkdir(parents=True)
    report = dict(started=now(), status="failed")
    try:
        build(args, folder, report)
        report["status"] = "passed"
    except subprocess.CalledProcessError as error:
        if error.output:
            print(error.output)
        raise
    finally:
        report["finished"] = now()
        write(folder/"report.json", report)


if __name__ == "__main__":
    main()

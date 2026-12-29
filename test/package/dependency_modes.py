# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Regression tests for dependency policy, cached selection and archive inspection."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from dependency_report import relation
from lgpl import external_archive
from pack import check_members


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError(args)


def configure(cmake, includes, libs):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        deps = Path(__file__).resolve().parents[2] / "cmake/Dependencies.cmake"
        (root / "CMakeLists.txt").write_text(
            'cmake_minimum_required(VERSION 3.18)\nproject(selection C)\n'
            f'include("{deps.as_posix()}")\n'
            'file(WRITE "${CMAKE_BINARY_DIR}/kinds" "${GMP_LINK_KIND};${MPFR_LINK_KIND}")\n')

        def run(mode, valid, build="build", options=()):
            dest = root / build
            cmd = [cmake, "-S", root, "-B", dest, "-DLIBIS_DEPENDENCY_LINKAGE=" + mode]
            result = subprocess.run(cmd + list(options), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if (result.returncode == 0) != valid:
                raise AssertionError(result.stdout.decode(errors="replace"))
            if valid:
                return (dest / "kinds").read_text().split(";")

        paths = [f"-D{name}_INCLUDE_DIR={inc}" for name, inc in zip(("GMP", "MPFR"), includes)]
        paths += [f"-D{name}_LIBRARY={lib}" for name, lib in zip(("GMP", "MPFR"), libs)]
        kinds = run("AUTO", True, options=paths)
        run("BAD", False)
        for mode in ("SHARED", "STATIC"):
            run(mode, kinds == [mode, mode])
        if sys.platform == "darwin" or sys.platform.startswith("linux"):
            suffix = ".dylib" if sys.platform == "darwin" else ".so"
            options = []
            for name, inc, lib in zip(("gmp", "mpfr"), includes, libs):
                prefix = root / name
                (prefix / "lib").mkdir(parents=True)
                (prefix / "include").symlink_to(inc, target_is_directory=True)
                for ext in (suffix, ".a"):
                    file = Path(lib).parent / ("lib" + name + ext)
                    if not file.exists():
                        print("Cached switch requires both archive and shared library", file)
                        return
                    (prefix / "lib" / file.name).symlink_to(file)
                options.append(f"-D{name.upper()}_ROOT={prefix}")
            for mode in ("AUTO", "STATIC", "SHARED"):
                selected = run(mode, True, "switch", options)
                if selected != ["STATIC" if mode == "STATIC" else "SHARED"] * 2:
                    raise AssertionError(selected)
            (root / "gmp/lib" / ("libgmp" + suffix)).unlink()
            run("SHARED", False, "missing", options)


def main():
    for symbols in ([], ["obj:"], ["_mpfr_init2"], ["___gmpz_init"], ["__gmpfr_printf"]):
        reject(external_archive, symbols)
    report = "File: a(ok.c.o)\nFormat: arm64\nFile: a(ok.c.o)\nFormat: x86_64\n"
    check_members(report, ["core/ok.c"], ["arm64", "x86_64"])
    reject(check_members, report.replace("ok.c.o", "gmp.o", 1), ["core/ok.c"], ["arm64", "x86_64"])
    reject(check_members, "", ["core/ok.c"], ["arm64"])
    if relation("gmp", {"gmp": []}, [{"gmp": ["libgmp.so"]}]) != "indirect":
        raise AssertionError("indirect dependency")
    reject(relation, "mpfr", {"mpfr": []}, [])
    configure(sys.argv[1], sys.argv[2:4], sys.argv[4:6])


if __name__ == "__main__":
    main()

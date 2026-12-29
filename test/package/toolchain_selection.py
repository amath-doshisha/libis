# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Test CMake target selection with preset probe results. No compiler is run."""
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[2]
RULES = ROOT/'cmake/distribution/Toolchain.cmake'
KNOWN = (RULES.parent/'targets.txt').read_text().splitlines()


class Selection(unittest.TestCase):
    def check_target(self, expected, compiler, cpu='x86_64', system='Windows',
                     msys='', runtime='MultiThreadedDLL', glibc=True):
        with TemporaryDirectory() as folder:
            flags = dict(APPLE=0, CMAKE_C_COMPILER_LOADED=1, CMAKE_SIZEOF_VOID_P=8,
                         CMAKE_C_COMPILER_ID=compiler, CMAKE_SYSTEM_NAME=system,
                         WIN32=int(system=='Windows'), MSVC=int(system=='Windows' and not msys),
                         MINGW=int(bool(msys)), CMAKE_C_COMPILER=f'C:/msys64/{msys}/bin/cc',
                         CMAKE_MSVC_RUNTIME_LIBRARY=runtime, LIBIS_GLIBC=int(glibc),
                         LIBIS_CPU_x86_64=int(cpu=='x86_64'), LIBIS_CPU_arm64=int(cpu=='arm64'))
            script = Path(folder)/'select.cmake'
            script.write_text('cmake_minimum_required(VERSION 3.20)\n' +
                              ''.join(f'set({k} "{v}")\n' for k,v in flags.items()) +
                              f'include([[{RULES.as_posix()}]])\n', encoding='utf-8')
            subprocess.run(['cmake', '-P', script], cwd=folder, check=True)
            actual = (Path(folder)/'toolchain.txt').read_text().splitlines()[0]
            self.assertEqual(actual, expected)
            if expected:
                self.assertIn(expected, KNOWN)

    def test_launchers(self):
        for profile in ('windows-msvc', 'windows-ucrt64', 'windows-clang64', 'linux'):
            folder = ROOT/'setup'
            settings = json.loads((folder/'profiles'/(profile+'.json')).read_bytes())
            self.assertEqual(settings['host'], 'Linux' if profile=='linux' else 'Windows')
            ps = profile=='windows-msvc'
            script = folder/(profile+('.ps1' if ps else '.sh'))
            text = script.read_text(encoding='utf-8')
            if ps:
                self.assertIn('windows-msvc @args', text)
                self.assertIn('exit $LASTEXITCODE', text)
            else:
                self.assertIn(profile+' "$@"', text)
                if profile.startswith('windows-'):
                    self.assertEqual(settings['shell'], profile.split('-')[1].upper())
                    self.assertIn('cygpath', text)

    def test_linux(self):
        self.check_target('linux/x86_64/clang', 'Clang', system='Linux')
        self.check_target('linux/aarch64/clang', 'Clang', system='Linux', cpu='arm64')
        self.check_target('', 'Clang', system='Linux', glibc=False)
        self.check_target('', 'GNU', system='Linux')

    def test_windows(self):
        self.check_target('windows/x64/msvc', 'MSVC')
        self.check_target('windows/x64/clang-cl', 'Clang')
        self.check_target('windows/x64/ucrt64', 'GNU', msys='ucrt64')
        self.check_target('windows/x64/clang64', 'Clang', msys='clang64')
        self.check_target('', 'Clang', msys='ucrt64')
        self.check_target('', 'MSVC', runtime='MultiThreaded')
        self.check_target('', 'MSVC', cpu='arm64')


if __name__ == '__main__':
    unittest.main()

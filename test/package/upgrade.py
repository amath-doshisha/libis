# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise old/new/rollback and removal on isolated POSIX installations."""
import argparse
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'cmake/distribution'))
from master import build_source, check, digest, install, verified


@contextmanager
def version(work, revision, target, current):
    with tempfile.TemporaryDirectory(dir=work) as path:
        temp = Path(path)
        archive = temp/'input.zip'
        subprocess.run(['git', 'archive', '--format=zip', '-o', archive, revision, 'src', 'cmake',
                        *(['LICENSE', 'THIRD-PARTY.md', 'THIRD-PARTY.ja.md', 'NOTICE.ja.md'] if current else []),
                        'samples', 'NOTICE.md', 'CMakeLists.txt', 'lib', 'test', 'include'],
                       cwd=root, check=True)
        src = temp/'checkout'
        with ZipFile(archive) as z:
            z.extractall(src)
        binary = src/'lib'/target/'libis.a'
        copy = temp/'copy'
        if current:
            install(src, target, copy)
        else:
            # Releases predating master.py used a direct copy.
            shutil.copytree(src/'include', copy/'include')
            (copy/'lib').mkdir()
            shutil.copyfile(binary, copy/'lib/libis.a')
        check(digest(binary) == digest(copy/'lib/libis.a'), 'copy changed')
        dest = temp/'installed'
        build_source(src, temp/'build', dest, ['-GNinja'])
        yield {'I': (src, binary), 'II': (copy, copy/'lib/libis.a'),
               'III': (dest, dest/'lib/libis.a')}


def exercise(work, paths, label):
    for route, (prefix, archive) in paths.items():
        exe = work/(label+route)
        cmd = [os.environ.get('CC', 'cc'), '-std=c11', '-I'+str(prefix/'include')]
        for name in ('MPFR_ROOT', 'GMP_ROOT'):
            if os.environ.get(name):
                cmd.extend(['-I'+os.environ[name]+'/include', '-L'+os.environ[name]+'/lib'])
        subprocess.run([*cmd, work/'main.c', archive, '-lmpfr', '-lgmp', '-lm', '-o', exe], check=True)
        check(subprocess.check_output([exe]) == b'difference = 1\n', route)
        print(label, route, digest(archive), 'passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target')
    parser.add_argument('previous', help='trusted previous Git commit')
    args = parser.parse_args()
    check(args.target in verified(root) and not args.target.startswith('windows/'), args.target)
    with tempfile.TemporaryDirectory() as path:
        work = Path(path)
        shutil.copyfile(root/'cmake/distribution/client/main.c', work/'main.c')
        with version(work, args.previous, args.target, False) as old:
            exercise(work, old, 'old')
            with version(work, 'HEAD', args.target, True) as new:
                for key in new:
                    check(digest(old[key][1]) != digest(new[key][1]), 'same binary: '+key)
                exercise(work, new, 'upgrade')
            check(all(not p.exists() for p, _ in new.values()), 'new files remain')
            exercise(work, old, 'rollback')
        check(all(not p.exists() for p, _ in old.values()) and (work/'main.c').is_file(),
              'removal failed')
        print('Both versions removed, user source retained')

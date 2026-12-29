# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Negative tests for whole-tree receipt and configuration errors."""
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'cmake/distribution'))
from master import check, verified, validate, install, example, build_source, mex_status


for plan in ({}, {'stable': None, 'mex': {}}, {'stable': 'R2026b', 'mex': {}}):
    status = mex_status(plan)
    check('None' not in status and 'build from source' in status, status)
check(mex_status({'stable': 'R2026b', 'mex': {'mexmaca64': [], 'mexw64': []}})
      == 'MEX R2026b: mexmaca64, mexw64', 'MEX targets')


def reject(name, operation):
    try:
        operation()
    except (ValueError, FileNotFoundError, FileExistsError) as error:
        print(name, 'rejected:', error)
    else:
        raise AssertionError(name)


with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    tree = folder/'tree'
    for part in ('include', 'src', 'lib', 'cmake', 'test', 'samples'):
        shutil.copytree(root/part, tree/part, ignore=shutil.ignore_patterns('.#*'))
    shutil.copyfile(root/'CMakeLists.txt', tree/'CMakeLists.txt')
    for name in ('LICENSE', 'NOTICE.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'THIRD-PARTY.md'):
        shutil.copyfile(root/name, tree/name)
    (tree/'include/.DS_Store').touch()
    archives = verified(tree)
    main = tree/'cmake/distribution/client/main.c'
    backup = main.read_bytes()
    main.unlink()
    reject('missing example', lambda: verified(tree))
    reject('missing example input', lambda: example(tree, folder/'retry'))
    check(not (folder/'retry').exists(), 'partial destination left behind')
    main.write_bytes(backup)
    example(tree, folder/'retry')
    reject('existing III', lambda: build_source(tree, folder/'work', folder/'retry', []))
    header = tree/'include/isys.h'
    old = header.read_bytes()
    header.write_bytes(old+b'/* other version */')
    reject('mixed header', lambda: verified(tree))
    header.unlink()
    reject('missing header', lambda: verified(tree))
    header.write_bytes(old)
    extra = tree/'include/unlisted.h'
    extra.touch()
    reject('unexpected header', lambda: verified(tree))
    extra.unlink()
    unexpected = tree/'lib/extra.a'
    unexpected.touch()
    reject('unexpected archive', lambda: verified(tree))
    unexpected.unlink()
    targets = tree/'cmake/distribution/targets.txt'
    original = targets.read_bytes()
    targets.write_bytes(original.split(b'\n', 1)[1])
    reject('incomplete target set', lambda: validate(tree))
    targets.write_bytes(original)
    copied = folder/'copied'
    install(tree, next(iter(archives)), copied)
    for name in ('LICENSE', 'NOTICE.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'THIRD-PARTY.md'):
        check((copied/name).read_bytes() == (tree/name).read_bytes(), name)
    check((copied/'THIRD-PARTY.txt').is_file(), 'missing source notices')
    for name in ('MT19937.txt', 'GeneralHashFunctions.txt', 'GPL-3.0.txt', 'LGPL-3.0.txt', 'README.md', 'README.ja.md'):
        check((copied/'licenses'/name).read_text(encoding='utf-8') ==
              (tree/'cmake/licenses'/name).read_text(encoding='utf-8'), name)
    reject('existing prefix', lambda: install(tree, next(iter(archives)), folder))
    demo = folder/'probe'
    demo.mkdir()
    (demo/'CMakeLists.txt').write_text(
        'cmake_minimum_required(VERSION 3.21)\nproject(probe NONE)\n'
        'find_package(libis CONFIG REQUIRED NO_DEFAULT_PATH PATHS "${prefix}")\n')
    result = subprocess.run(['cmake', '-S', demo, '-B', folder/'build', '-Dprefix='+str(tree)],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    check(result.returncode and 'Missing libisTargets.cmake' in result.stdout, result.stdout)
    print('source prefix rejected with corrective instructions')

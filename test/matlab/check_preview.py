# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Verify preview archives and their native entry points without loading MATLAB."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
matlab = root / 'matlab'


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def run(*args):
    return subprocess.check_output(args, text=True)


def check_binary(path, api, ext):
    if ext == 'mexw64':
        info = run('llvm-readobj', '--coff-exports', '--coff-imports', path)
        require('Format: COFF-x86-64' in info, path)
        for dll in ('libmex.dll', 'libmx.dll'):
            require('Name: ' + dll in info, dll)
        exports = set(re.findall(r'Export \{[^}]*?Name: (\w+)', info))
        imports = set(re.findall(r'Symbol: (mx\w+|mex\w+) ', info))
    else:
        info = run('llvm-readobj', '--file-headers', path)
        require('Format: elf64-x86-64' in info and 'Type: SharedObject' in info, path)
        exports = set(run('llvm-nm', '-D', '--defined-only', '--just-symbol-name', path).split())
        imports = set(run('llvm-nm', '-D', '--undefined-only', '--just-symbol-name', path).split())
    require({'mexFunction', 'mexfilerequiredapiversion'} <= exports, path)
    expected = 'mxGetComplexDoubles_800' if api == 'R2018a' else 'mxGetPi'
    require(any(name.startswith(expected) for name in imports), (path, expected, imports))
    error_fn = 'mexErrMsgIdAndTxt_800' if api == 'R2018a' else 'mexErrMsgIdAndTxt'
    require(error_fn in imports, path)


def check(ext, variants):
    directory = matlab / 'dist' / 'preview'
    kit = directory / f'libis-matlab-R2026b-{ext}-UNVERIFIED.zip'
    digest = sha256(kit.read_bytes()).hexdigest()
    require(kit.with_suffix('.sha256').read_text().strip() == f'{digest}  {kit.name}', kit)
    with ZipFile(kit) as z:
        entries = z.namelist()
        sums = z.read('SHA256SUMS').decode().splitlines()
        require(len(entries) == len(set(entries)) == len(sums)+1, kit)
        require(set(entries) == {line[66:] for line in sums} | {'SHA256SUMS'}, kit)
        for line in sums:
            name = line[66:]
            require(not Path(name).is_absolute() and '..' not in Path(name).parts, name)
            require(sha256(z.read(name)).hexdigest() == line[:64], name)
        meta = json.loads(z.read('BUILD.json'))
        require('NOT tested in MATLAB' in meta['scope'] and meta['extension'] == ext, kit)
        require(meta['release'] == 'R2026b', kit)
        require({n for n in entries if '/multi_mex.' in n} ==
                {row['file'] for row in meta['binaries']}, kit)
        for name in entries:
            if name.endswith('.m'):
                require(z.read(name) == (root / name).read_bytes(), name)
        expected = {(v, a) for v in variants for a in ('R2017b','R2018a')}
        for row in meta['binaries']:
            path = Path(row['file'])
            variant, api = path.parts[-3:-1]
            expected.remove((variant, api))
            require(path.as_posix() == f'matlab/bin/R2026b/{ext}/{variant}/{api}/multi_mex.{ext}', path)
            target = f'windows/x64/{variant}' if ext == 'mexw64' else 'linux/x86_64/clang'
            require(row['target'] == target, target)
            archive = 'libis.lib' if variant in ('msvc', 'clang-cl') else 'libis.a'
            require(sha256((root/'lib'/target/archive).read_bytes()).hexdigest() ==
                    row['library_sha256'], target)
            src = matlab / 'preview' / 'R2026b' / ext / variant / api / ('multi_mex.'+ext)
            require(z.read(row['file']) == src.read_bytes(), src)
            require(sha256(src.read_bytes()).hexdigest() == row['sha256'], src)
            check_binary(src, api, ext)
            print(ext, variant, api, 'archive and entry points OK')
        require(not expected, expected)


if __name__ == '__main__':
    check('mexw64', ('msvc','clang-cl','ucrt64','clang64'))
    check('mexa64', ('clang',))

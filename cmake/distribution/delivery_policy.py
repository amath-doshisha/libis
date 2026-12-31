# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Offline checks for source deliveries, including embedded C kits."""
from hashlib import sha256
from pathlib import Path
import re
from zipfile import BadZipFile, ZipFile

SDK_FILES = {
    'mex.h', 'matrix.h', 'mat.h', 'engine.h', 'tmwtypes.h', 'mex.hpp',
    'mexadapter.hpp', 'matlabengine.hpp', 'matlabdataarray.hpp', 'mexversion.rc',
    'c_mexapi_version.c', 'cpp_mexapi_version.cpp', 'mclmcrrt.h', 'mclmcr.h',
    'libis-local-build.json', 'libis-build.json', 'contract-review.json',
    'contract-review.md', 'source-provenance.tsv', 'source-review.md',
    'release-decision.md', 'review-status.json',
    'finstallationkey.txt', 'license.dat', 'network.lic', 'license_agreement.txt',
}
BLOCKED = {'.o', '.obj', '.dylib', '.dll', '.exe', '.so', '.jar', '.ctf', '.p',
           '.lic', '.key', '.pem', '.pfx', '.p12', '.tar', '.gz', '.7z', '.rar'}
# Use byte patterns on both source text and strings embedded in static objects.
PRIVATE_PATH = re.compile(rb'(?i)(?:/(?:users|home)/[^/\s"\']+/|'
                          rb'/(?:private/tmp)/[^/\s"\']+/|/tmp/libis-[\w.-]+/|'
                          rb'/(?:applications|usr/local|opt|program files)/matlab[/_.-]?r\d{4}[ab])')
CREDENTIAL = re.compile(
    rb'(?im)(?:\b(?:password|passwd|api[_-]?key|access[_-]?token|license[_-]?number|'
    rb'fileinstallationkey|mlm_license_file|lm_license_file)\b["\']?\s*[:=]\s*["\']?[^\s"\';,}]+'
    rb'|^\s*(?:INCREMENT|FEATURE)\s+\S+\s+MLM\b|-----BEGIN (?:[A-Z0-9 ]+ )?PRIVATE KEY-----)')
SDK_TEXT = re.compile(rb'(?im)(?:copyright[^\r\n]{0,100}the mathworks,? inc|'
                      rb'\bvoid\s+mexfilerequiredapiversion\s*\(|'
                      rb'^\s*#\s*(?:ifndef|define)\s+_*(?:MEX|MATRIX|TMWTYPES)_H_*\b)')
NATIVE = (b'MZ', b'\x7fELF', b'PK\x03\x04', b'PK\x05\x06', b'!<arch>\n',
          b'\xcf\xfa\xed\xfe', b'\xfe\xed\xfa\xcf', b'\xca\xfe\xba\xbe', b'\xca\xfe\xba\xbf')


def reject(name, reason):
    # Do not print matched values or file contents.
    raise ValueError(f'D1-4: {reason}: {name}')


# Only these MATLAB private functions belong in a source delivery.
SCOPED_HELPERS = frozenset({'setup/private/libis_manage.m', 'matlab/tools/private/libis_gateway_paths.m',
                            'matlab/tools/private/libis_compiler_id.m'})

def check_name(name):
    key = name.lower()
    path = Path(key)
    if ('\\' in key or ':' in key or key.startswith('/') or '..' in key.split('/') or
            path.suffix.startswith('.mex') or path.suffix in BLOCKED or
            re.search(r'\.so(?:\.\d+)+$', key) or path.name in SDK_FILES or
            path.name == '.env' or path.name.startswith('.env.') or
            ('private' in path.parts and name not in SCOPED_HELPERS) or
            {'chatgpt', 'matlabruntime', 'matlab_runtime'} & set(path.parts) or
            key.startswith(('setup/compat/', 'matlab/dist/', 'matlab/preview/', 'matlab/bin/r20')) or
            (key.startswith('matlab/') and path.suffix not in
             ('.m', '.c', '.h', '.md', '.py', '.sha256') and key != 'matlab/makefile')):
        reject(name, 'MATLAB source only')


def check_data(name, raw, *, archive=False):
    if archive:
        if not raw.startswith((b'!<arch>\n', b'\xca\xfe\xba\xbe', b'\xca\xfe\xba\xbf')):
            reject(name, 'invalid static archive')
        if any(symbol in raw for symbol in (b'mexFunction', b'mexfilerequiredapiversion',
                                            b'libmex.dll', b'mxCreateDoubleMatrix', b'libmx.dll')):
            reject(name, 'MATLAB linkage in C library')
    elif b'\0' in raw or raw.startswith(NATIVE) or name.lower().endswith(('.zip', '.a', '.lib')):
        reject(name, 'unexpected binary')
    if b'LIBIS_PRIVATE_' + b'REVIEW_V1' in raw:
        reject(name, 'private review record')
    if SDK_TEXT.search(raw):
        reject(name, 'possible MathWorks source')
    if CREDENTIAL.search(raw):
        reject(name, 'possible credential or license data')
    if PRIVATE_PATH.search(raw.replace(b'\\\\', b'/').replace(b'\\', b'/')):
        reject(name, 'local path')


def check_kit(path):
    try:
        with ZipFile(path) as kit:
            if len(kit.namelist()) != len(set(kit.namelist())):
                reject(path.name, 'duplicate C kit entries')
            for entry in kit.infolist():
                check_name(entry.filename)
                check_data(entry.filename, kit.read(entry),
                           archive=entry.filename in ('lib/libis.a', 'lib/libis.lib'))
    except BadZipFile as error:
        raise ValueError(f'Invalid C kit: {path.name}') from error


RUNTIME_LIST = 'matlab/runtime.sha256'
SOURCE_LIST = 'cmake/distribution/matlab-sources.sha256'
RUNTIME_DIRS = ('matlab/@multi', 'matlab/bin', 'test/matlab')
SOURCE_DIRS = ('matlab/tools', 'setup', 'test/setup', 'samples/matlab/project')
SAMPLES = {'samples/matlab/'+name+'.m' for name in (
    'basic', 'cancellation', 'interval_basics', 'linear_system', 'machine_epsilon',
    'matrix_conversion', 'plot_eigenvalues', 'prescribed_spectrum',
    'sample_bidiag_lower', 'sample_bidiag_upper', 'sample_matTN')}


def matlab_role(name):
    """Match libis_verify and the subset accepted by libis_install."""
    if not name.endswith('.m'):
        return SOURCE_LIST
    folder = name.rpartition('/')[0]
    if name in SCOPED_HELPERS or name in ('libis.m', 'matlab/make.m') or folder in SOURCE_DIRS:
        return SOURCE_LIST
    if folder in (*RUNTIME_DIRS, 'matlab') or name in SAMPLES:
        return RUNTIME_LIST
    raise ValueError('Unclassified MATLAB file: '+name)


def _read_matlab_list(root, listing):
    entries = {}
    manifest = root/listing
    if manifest.is_symlink():
        raise ValueError('Linked MATLAB manifest: '+listing)
    for number, line in enumerate(manifest.read_text(encoding='utf-8').splitlines(), 1):
        match = re.fullmatch(r'([0-9a-f]{64})  ([a-zA-Z0-9_@.-]+(?:/[a-zA-Z0-9_@.-]+)*)', line)
        if not match or any(p in ('.', '..') for p in match[2].split('/')):
            raise ValueError(f'Invalid MATLAB entry: {listing}:{number}')
        digest, name = match.groups()
        if name in entries:
            raise ValueError(f'Duplicate MATLAB entry: {name} in {listing}')
        entries[name] = digest
    return entries


def check_roles(listing, entries):
    for name in entries:
        expected = matlab_role(name)
        if listing != expected:
            raise ValueError(f'{name}: expected {expected}, found {listing}')
        if listing == RUNTIME_LIST and not re.fullmatch(r'[A-Za-z0-9_]+\.m', name.split('/')[-1]):
            raise ValueError('Invalid runtime filename: '+name)


def read_matlab_list(root, listing):
    entries = _read_matlab_list(root, listing)
    check_roles(listing, entries)
    return entries


def check_runtime_coverage(root, names):
    # User-created examples are handled by libis_verify.checkSamples.
    required = SAMPLES | {'matlab/@multi/multi.m', 'matlab/bin/libis_setup.m',
                          'matlab/bin/libis_verify.m', 'test/matlab/test_multi_gateway.m'}
    for folder in (*RUNTIME_DIRS, 'matlab'):
        for file in (root/folder).glob('*.m'):
            name = file.relative_to(root).as_posix()
            if name != 'matlab/make.m':
                required.add(name)
    missing = required.difference(names)
    if missing:
        raise ValueError(f'Missing from {RUNTIME_LIST}: {", ".join(sorted(missing))}')


def check_source_coverage(root, names):
    # Only scan source directories. Never traverse generated builds or personal trees.
    for folder in ('setup', 'test', 'matlab', 'samples/matlab'):
        for file in (root/folder).rglob('*.m'):
            name = file.relative_to(root).as_posix()
            if file.parent == root/'samples/matlab' or name.startswith('matlab/dist/'):
                continue
            if name not in names:
                raise ValueError(f'Missing from {matlab_role(name)}: {name}')
    for file in root.glob('*.m'):
        if file.name not in names:
            raise ValueError(f'Missing from {matlab_role(file.name)}: {file.name}')


def matlab_sources(root):
    runtime = _read_matlab_list(root, RUNTIME_LIST)
    sources = _read_matlab_list(root, SOURCE_LIST)
    duplicates = runtime.keys() & sources.keys()
    if duplicates:
        raise ValueError(f'Duplicate MATLAB entry: {min(duplicates)} in {RUNTIME_LIST} and {SOURCE_LIST}')
    check_roles(RUNTIME_LIST, runtime)
    check_roles(SOURCE_LIST, sources)
    return {**runtime, **sources}


def matlab_source_only(names, root=None):
    expected = matlab_sources(root) if root else {}
    for name in names:
        check_name(name)
        if root is None:
            continue
        path = root/name
        if path.is_symlink() or not path.is_file():
            reject(name, 'expected a regular file')
        if re.fullmatch(r'lib/dist/libis-[^/]+\.zip', name):
            check_kit(path)
            continue
        raw = path.read_bytes()
        static = re.fullmatch(r'lib/[^/]+/[^/]+/[^/]+/libis\.(?:a|lib)', name)
        check_data(name, raw, archive=bool(static))
        generated = ('matlab/README.md', 'matlab/README.ja.md', 'matlab/runtime.sha256')
        if name in expected or (name.startswith(('matlab/', 'setup/')) and name not in generated) or name.lower().endswith('.m'):
            if expected.pop(name, None) != sha256(raw.replace(b'\r\n', b'\n')).hexdigest():
                reject(name, 'unlisted or changed MATLAB source')
    if expected:
        reject(sorted(expected)[0], 'missing MATLAB source')

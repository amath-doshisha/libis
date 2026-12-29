# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Register accepted C archives in a development checkout. Never publish or stage Git changes."""
import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from zipfile import ZipFile

from master import ROOT, check, digest, ignored

SCHEMA = 'libis-static-v1'
COUNTS = dict(samples=7, client=2, regression=17)
LEDGERS = {'MASTER.json', 'TESTS.json', 'SHA256SUMS'}
BASE = {'README.md', 'README.ja.md', 'legacy.mk'}


def load(path):
    digest(path)
    return json.loads(path.read_bytes())


def hashed(data):
    return sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def filename(target):
    return 'libis.lib' if target.endswith(('/msvc', '/clang-cl')) else 'libis.a'


def targets(root):
    return (root/'cmake/distribution/targets.txt').read_text().splitlines()


# Compare earlier registrations against their original document-only install rules.
# Match complete lines. Any different compiler, target or flag remains a new input.
DOCUMENT_RULES = {
    'CMakeLists.txt': [
        (b'  cmake/licenses/GPL-3.0.txt cmake/licenses/LGPL-3.0.txt cmake/licenses/README.md cmake/licenses/README.ja.md\n',
         b'  cmake/licenses/GPL-3.0.txt cmake/licenses/LGPL-3.0.txt cmake/licenses/README.md\n'),
        (b'install(FILES LICENSE NOTICE.md NOTICE.ja.md THIRD-PARTY.md THIRD-PARTY.ja.md "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt"\n',
         b'install(FILES LICENSE NOTICE.md THIRD-PARTY.md "${CMAKE_CURRENT_BINARY_DIR}/THIRD-PARTY.txt"\n'),
        (b'install(FILES samples/CMakeLists.txt samples/examples.cmake samples/README.md samples/README.ja.md DESTINATION "${sample_dir}")\n',
         b'install(FILES samples/CMakeLists.txt samples/examples.cmake samples/README.md DESTINATION "${sample_dir}")\n'),
    ],
    'cmake/CheckLegal.cmake.in': [
        (b'  set(required LICENSE NOTICE.md NOTICE.ja.md THIRD-PARTY.md THIRD-PARTY.ja.md THIRD-PARTY.txt\n',
         b'  set(required LICENSE NOTICE.md THIRD-PARTY.md THIRD-PARTY.txt\n'),
        (b'      licenses/MT19937.txt licenses/GeneralHashFunctions.txt licenses/README.md licenses/README.ja.md\n',
         b'      licenses/MT19937.txt licenses/GeneralHashFunctions.txt licenses/README.md\n'),
    ],
    'cmake/MatlabRuntime.cmake': [
        (b'install(FILES matlab/DISTRIBUTION.md matlab/DISTRIBUTION.ja.md DESTINATION "${CMAKE_INSTALL_DATADIR}/doc/libis")\n',
         b'install(FILES matlab/DISTRIBUTION.md DESTINATION "${CMAKE_INSTALL_DATADIR}/doc/libis")\n'),
    ],
}


def inputs(root, *, previous_docs=False):
    """Hash C compilation inputs, independent of Git HEAD and packaging documents."""
    names = {'CMakeLists.txt', 'cmake/distribution/Toolchain.cmake'}
    for folder in ('src', 'cmake', 'include'):
        for p in (root/folder).rglob('*'):
            if not p.is_file() or ignored(p.name):
                continue
            name = p.relative_to(root).as_posix()
            if folder == 'cmake' and ('distribution/' in name or 'licenses/' in name):
                continue
            if p.suffix in ('.c', '.h', '.txt', '.cmake', '.in', '.def'):
                names.add(name)
    files = {n:digest(root/n) for n in names}
    if previous_docs:
        for name, pairs in DOCUMENT_RULES.items():
            if name not in files:
                continue
            lines = (root/name).read_bytes().splitlines(keepends=True)
            for current, previous in pairs:
                if lines.count(current) == 1:
                    lines[lines.index(current)] = previous
            files[name] = sha256(b''.join(lines)).hexdigest()
    headers = {n:v for n,v in files.items() if n.startswith('include/')}
    return dict(source_sha256=hashed(files), headers_sha256=hashed(headers))


def transport_keys(target):
    return {origin+'|'+kind+':'+target for origin in ('zip', 'clone') for kind in ('C', 'README')}


def checksums(rows):
    return ''.join(rows[t]['binary_sha256']+'  '+t+'/'+filename(t)+'\n' for t in sorted(rows)).encode()


def inspect(root=ROOT, lib=None):
    """Invalid metadata fails closed. Intact stale entries remain available for replacement."""
    lib = lib or root/'lib'
    check(lib.is_dir() and not lib.is_symlink(), 'invalid lib directory')
    paths = set()
    for p in lib.rglob('*'):
        check(not p.is_symlink(), 'symlink in lib')
        if not p.is_dir() and not ignored(p.name):
            paths.add(p.relative_to(lib).as_posix())
    known = targets(root)
    states = dict.fromkeys(known, 'MISSING')
    if paths == BASE:
        return states, {}, {}
    meta = load(lib/'MASTER.json')
    rows = meta['targets']
    check(meta['records_sha256']==hashed(rows), 'corrupt registry records')
    tests = load(lib/'TESTS.json')
    check(meta['schema']==SCHEMA and rows and set(rows)<=set(known) and
          set(rows)==set(tests['targets']) and meta['tests_sha256']==digest(lib/'TESTS.json'),
          'invalid development ledger')
    check(paths == BASE | LEDGERS | {t+'/'+filename(t) for t in rows}, 'unexpected or missing lib files')
    check((lib/'SHA256SUMS').read_bytes()==checksums(rows), 'invalid SHA256SUMS')
    current = inputs(root)
    previous = inputs(root, previous_docs=True)
    for t, item in rows.items():
        proof = tests['targets'][t]
        match = any(all(item[k] == v for k, v in fp.items()) for fp in (current, previous))
        # Only stale entries may retain evidence from the smaller suite.
        valid_counts = proof['tests']==COUNTS or (not match and proof['tests']==dict(COUNTS, regression=14))
        check(proof['target']==item['target']==t and proof['status']=='passed' and
              valid_counts and set(item['logs'])==transport_keys(t) and
              all(re.fullmatch('[0-9a-f]{64}', v) for v in [*item['logs'].values(),item['inventory']]) and
              proof['configuration']=='Release static' and proof['bundled_dependencies']==[] and
              proof['archive']=='lib/'+filename(t) and re.fullmatch('[0-9a-f]{40}',item['source']) and
              all(proof[k]==item[k] for k in ('source','compiler','GMP','MPFR')) and
              digest(lib/t/filename(t))==proof['sha256']==proof['archive_sha256']==item['binary_sha256'],
              'INVALID '+t)
        states[t] = 'PASS' if match else 'STALE'
    return states, rows, tests['targets']


def available(root):
    states, _, _ = inspect(root)
    return {t:root/'lib'/t/filename(t) for t,s in states.items() if s=='PASS'}


def repack(root, records, output):
    """Reproduce the tested ZIP bytes with the registered binary. Keep private reports external."""
    states, _, tests = inspect(root)
    result = {}
    for target, (row, _, template) in records.items():
        check(states.get(target)=='PASS' and row==tests[target], 'unregistered kit '+target)
        binary = root/'lib'/target/filename(target)
        dest = output/template.name
        with ZipFile(template) as old, ZipFile(dest,'x') as new:
            check(old.namelist().count(row['archive'])==1, 'ambiguous archive')
            for entry in old.infolist():
                data = binary.read_bytes() if entry.filename==row['archive'] else old.read(entry)
                new.writestr(entry, data)
        check(digest(dest)==row['zip_sha256'], 'ZIP reproduction mismatch '+target)
        result[target] = row, binary, dest
    return result


def verify_trials(folder, report, t, row, inventory):
    from acceptance import validate_result
    check(report['inventory']==inventory and report['builds'][t]==row and not report['failed']
          and report['zip_roundtrip']=='passed' and report['publication']=='HOLD' and
          all(report['delivery'][k]=='passed' for k in ('inventory','documents','zip','local_clone')),
          'acceptance mismatch '+t)
    logs = {}
    for key in sorted(transport_keys(t)):
        origin, label = key.split('|')
        result = report['checks'][key]
        check(result['status']=='passed', 'missing trial '+key)
        validate_result(label, result, folder)
        log = folder/result['log']
        check(log.read_bytes().startswith(('TRANSPORT '+origin+'\nINVENTORY '+inventory+'\n').encode()),
              'wrong acceptance inventory')
        if label.startswith('C:'):
            routes = result['details']['routes']
            check(all(routes[k]['archive_sha256']==row['sha256'] for k in ('I','II')), 'archive mismatch')
        logs[key] = digest(log)
    return logs


def accepted(work, folder, target):
    import candidate as c
    report = load(folder/'report.json')
    plan = c.selection(report['selection'])
    rev = plan['source']
    check(target in targets(ROOT) and target in plan['c'] and plan['phase'] in ('candidate','release')
          and not plan['mex'], 'expected static candidate')
    # Reconstruct the actual tested inventory from the pinned revision and original kits.
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp)
        c.assemble(tree, plan, work)
        inventory = hashed(c.snapshot(tree))
        delivered = load(tree/'lib/TESTS.json')['targets'][target]
        fp = inputs(tree)
        check(fp==inputs(ROOT), 'STALE build inputs')
        headers = {p.name:digest(p) for p in (tree/'include').glob('*.h')}
    row, binary, _ = c.c_record(work,target,rev)
    build = load(work/'c'/target/'report.json')
    check(headers==build['toolchain']['headers'], 'header mismatch')
    logs = verify_trials(folder, report, target, delivered, inventory)
    info = {k:row[k] for k in ('target','source','compiler','GMP','MPFR')}
    info.update(fp, binary_sha256=row['sha256'], logs=logs, inventory=inventory,
                tested_at=build['finished'], registered_at=datetime.now(timezone.utc).isoformat())
    return info, row, binary


def snapshot(lib):
    check(lib.is_dir() and not lib.is_symlink(), 'invalid lib directory')
    files = {}
    for path in lib.rglob('*'):
        check(not path.is_symlink(), 'symlink in lib')
        if not path.is_dir() and not ignored(path.name):
            files[path.relative_to(lib)] = digest(path)
    return files


def put(source, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=dest.parent, prefix='.libis-write-', delete=False) as f:
        tmp = Path(f.name)
    try:
        shutil.copy2(source, tmp)
        check(digest(tmp) == digest(source), 'copy mismatch: '+str(dest))
        tmp.replace(dest)
    finally:
        tmp.unlink(missing_ok=True)


def replace(lib, stage, backup):
    old = snapshot(lib)
    stage.stat()
    new = snapshot(stage)
    check(old.keys() <= new.keys(), 'registration cannot remove existing files')
    changed = sorted((p for p in new if new[p] != old.get(p)),
                     key=lambda p: (p.name == 'MASTER.json', p.name in LEDGERS, str(p)))
    if not changed:
        return
    shutil.copytree(lib, backup)
    check(snapshot(backup) == old == snapshot(lib), 'lib changed during backup')
    written = []
    try:
        for p in changed:
            dest = lib/p
            check((digest(dest) if dest.exists() else None) == old.get(p), 'concurrent edit: '+str(p))
            written.append(p)
            put(stage/p, dest)
        check(snapshot(lib) == new, 'installed file set differs')
        inspect(lib.parent)
    except BaseException:
        # A failed rollback leaves the complete prior tree for manual recovery.
        check(snapshot(backup) == old, 'backup changed; inspect before restoring')
        for p in reversed(written):
            dest = lib/p
            if dest.exists() and digest(dest) == new[p]:
                if p in old:
                    put(backup/p, dest)
                else:
                    dest.unlink()
        for p in old:
            if not (lib/p).exists():
                put(backup/p, lib/p)
        check(snapshot(lib) == old, 'rollback incomplete; retain .libis-static-previous')
        shutil.rmtree(backup)
        raise
    shutil.rmtree(backup)


@contextmanager
def transaction(root):
    lock = root/'.libis-static-lock'
    lock.mkdir()
    try:
        backup = root/'.libis-static-previous'
        check(not backup.exists(), 'recover the previous lib tree before retrying')
        initial = snapshot(root/'lib')
        with tempfile.TemporaryDirectory(prefix='libis-register-') as temp:
            stage = Path(temp)/'lib'
            yield stage
            check(snapshot(root/'lib') == initial, 'lib changed while preparing registration')
            inspect(root, stage)
            replace(root/'lib', stage, backup)
    finally:
        lock.rmdir()


def register(work, requests):
    import candidate as c
    lib = ROOT/'lib'
    check(load(ROOT/c.META)['source']=='HEAD' and not (ROOT/'DELIVERY.json').exists(),
          'development checkout required')
    check(not c.git('diff','--cached','--name-only','--','lib'), 'commit staged lib changes first')
    with transaction(ROOT) as stage:
        _, rows, tests = inspect(ROOT)
        shutil.copytree(lib,stage)
        for target, folder in requests:
            item, row, src = accepted(work,Path(folder),target)
            dest = stage/target/filename(target)
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,dest)
            rows[target], tests[target] = item, row
        c.write(stage/'TESTS.json',dict(targets=tests))
        (stage/'SHA256SUMS').write_bytes(checksums(rows))
        c.write(stage/'MASTER.json',dict(schema=SCHEMA,targets=rows,records_sha256=hashed(rows),tests_sha256=digest(stage/'TESTS.json')))
        states, _, _ = inspect(ROOT,stage)
        check(all(states[t]=='PASS' for t,_ in requests), 'inputs changed during registration')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path)
    parser.add_argument('--add', nargs=2, action='append', metavar=('TARGET','ACCEPT_DIR'))
    parser.add_argument('--require-archive',type=Path,help='check a legacy Make input')
    args = parser.parse_args()
    if args.require_archive:
        check(not args.add, 'registration and verification are separate')
        from master import verified
        check(args.require_archive.resolve() in {p.resolve() for p in verified(ROOT).values()},
              'unavailable or stale archive')
        return 0
    if args.add:
        check(args.work and len({t for t,_ in args.add})==len(args.add), 'need --work and unique targets')
        register(args.work.resolve(),args.add)
    states, _, _ = inspect()
    for t,v in states.items():
        print(v,t)
    return int('STALE' in states.values())


if __name__=='__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        raise SystemExit('INVALID: '+str(error))

# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Offline master preflight and receipt verification. Never pushes or fetches."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile
from delivery_policy import SCOPED_HELPERS, RUNTIME_LIST, SOURCE_LIST
from master import ROOT, check, digest, verified, ignored, verify_source, matlab_source_only, staged

REMOTE = 'https://github.com/amath-doshisha/libis'


def git(root, *args):
    return subprocess.check_output(['git', '-c', 'core.autocrlf=false', *args], cwd=root).decode().strip()


def scoped_member(name, directory):
    return any(name == (item.rpartition('/')[0] if directory else item) for item in SCOPED_HELPERS)


def files(tree):
    result = {}
    for p in tree.rglob('*'):
        rel = p.relative_to(tree)
        if rel.parts[0] == '.git' or ignored(p.name):
            continue
        check(not p.is_symlink(), str(rel))
        if not scoped_member(rel.as_posix(), p.is_dir()):
            check(not {'chatgpt', 'private', 'ex', '.git'}.intersection(
                part.lower() for part in rel.parts), str(rel))
        if p.is_file():
            result[rel.as_posix()] = digest(p)
    return result


def history(root, revision):
    """Audit raw trees reachable from local refs, including files omitted by git archive."""
    check(git(root, 'rev-parse', '--is-shallow-repository') == 'false', 'full history required')
    check(not git(root, 'replace', '-l'), 'unexpected replacement refs')
    seen = set()
    for row in git(root, 'log', '--all', revision, '--format=%H %T').splitlines():
        commit, tree = row.split()
        if tree in seen:
            continue
        seen.add(tree)
        listing = subprocess.check_output(['git','ls-tree','-rz',commit],cwd=root)
        entries = {}
        for item in listing.split(b'\0')[:-1]:
            header, name = item.decode().split('\t',1)
            mode, kind, oid = header.split()
            check(mode in ('100644','100755') and kind=='blob' and
                  all(p not in ('','.','..','.git','ex') for p in name.lower().split('/')),
                  'unsupported historical file at '+commit)
            entries[name] = oid
        matlab_source_only(entries)
        missing = sorted({RUNTIME_LIST, SOURCE_LIST} - entries.keys())
        check(not missing, f'Cannot verify historical commit {commit}: missing MATLAB inventory {missing}')
        with tempfile.TemporaryDirectory() as tmp:
            stage = Path(tmp)
            with subprocess.Popen(['git','cat-file','--batch'], cwd=root,
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
                for name, oid in entries.items():
                    proc.stdin.write((oid+'\n').encode())
                    proc.stdin.flush()
                    actual, kind, length = proc.stdout.readline().split()
                    check(actual.decode()==oid and kind==b'blob', 'missing historical blob')
                    data = proc.stdout.read(int(length))
                    check(len(data)==int(length) and proc.stdout.read(1)==b'\n','truncated blob')
                    path = stage/name
                    path.parent.mkdir(exist_ok=True,parents=True)
                    with path.open('xb') as out:
                        out.write(data)
                proc.stdin.close()
                check(proc.wait()==0,'git cat-file failed')
            matlab_source_only(entries, stage)
    check(seen, 'missing Git history')
    return len(seen)


def extract(path, dest):
    with ZipFile(path) as z:
        names = z.namelist()
        check(len(names) == len(set(names)), 'duplicate ZIP paths')
        for name in names:
            check(name.startswith('libis-master/') and '..' not in name.split('/')
                  and '\\' not in name and ':' not in name, name)
        for entry in z.infolist():
            parts = entry.filename.rstrip('/').split('/')
            check([part.lower() for part in parts[1:3]] != ['setup', 'compat'], 'obsolete setup folder')
            if scoped_member(entry.filename[len('libis-master/'):].removesuffix('/'), entry.is_dir()):
                parts = parts[:1]
            check(all(part and part.lower() not in ('.','.git','private','chatgpt','ex') and
                      not ignored(part) for part in parts) and
                  (entry.external_attr >> 16) & 0o170000 in (0,0o100000,0o040000),
                  'unexpected archive member')
        z.extractall(dest)
    return Path(dest)/'libis-master'


def master_commit(root):
    check(git(root, 'branch', '--show-current') == 'master', 'expected master')
    check(not git(root, 'status', '--porcelain', '--untracked-files=all'), 'dirty checkout')
    return git(root, 'rev-parse', 'HEAD')


def receipt(tree, revision, index):
    def read(name):
        return json.loads((tree/name).read_bytes()) if (tree/name).is_file() else {}
    plan=read('cmake/distribution/selection.json')
    targets=read('lib/TESTS.json').get('targets',{})
    return dict(schema=1,repository=REMOTE,branch='master',commit=revision,files=index,
                **({'approval':'not granted'} if plan.get('phase')=='release' else {}),
                publication='HOLD',selection=plan,source=plan.get('source',revision),
                targets={name:[row['source'],row['package_revision']] for name,row in targets.items()})


def prepare(out, source_only=False):
    revision = master_commit(ROOT)
    check(git(ROOT, 'remote', 'get-url', '--push', '--all', 'libis').removesuffix('.git')
          == REMOTE, 'unexpected push destination')
    matlab_source_only(git(ROOT, '-c', 'core.quotePath=false', 'ls-tree', '-r', '--name-only',
                           revision).splitlines())
    print('Reviewed Git trees:', history(ROOT,revision))
    with staged(out) as stage:
        prepare_archive(stage, revision, source_only)


def prepare_archive(out, revision, source_only):
    archive = out/'libis-master.zip'
    git(ROOT, 'archive', '--format=zip', '--prefix=libis-master/', '-o', str(archive), revision)
    with tempfile.TemporaryDirectory() as tmp:
        root = extract(archive, tmp)
        index = files(root)
        matlab_source_only(index, root)
        check(set(index) == set(git(ROOT, '-c', 'core.quotePath=false', 'ls-tree',
                                    '-r', '--name-only', revision).splitlines()), 'archive exclusions')
        if source_only:
            verify_source(root, only=True)
            targets = {}
        else:
            verified(root)
            targets = json.loads((root/'lib/TESTS.json').read_bytes())['targets']
        for tag in {item['source'] for item in targets.values()}:
            check(not git(ROOT, 'diff', '--name-only', tag, revision, '--', 'src', 'include',
                          'CMakeLists.txt', 'cmake/Files.cmake', 'cmake/public-headers.txt', 'cmake/private-headers.txt',
                          'cmake/public-symbols.txt', 'cmake/msvc', 'cmake/Dependencies.cmake'),
                  'source drift since '+tag)
        data = receipt(root,revision,index)
        (out/'receipt.json').write_text(json.dumps(data, indent=2), encoding='utf-8')
    print('Local only:', revision, len(index), 'files')


def receive(args):
    record = json.loads(args.receipt.read_bytes())
    check(record.get('schema')==1, 'regenerate receipt with schema 1')
    check(record['repository'] == REMOTE and record['branch'] == 'master', 'unexpected origin')
    matlab_source_only(record['files'])
    clone = args.clone.resolve()
    check(master_commit(clone) == record['commit'], 'wrong checkout revision')
    print('Reviewed clone trees:', history(clone,record['commit']))
    if not args.local:
        check(git(clone, 'remote', 'get-url', 'origin').removesuffix('.git') == REMOTE,
              'unexpected clone origin')
    with tempfile.TemporaryDirectory() as tmp:
        unpacked = extract(args.zip, Path(tmp)/'展開 先')
        for tree in (unpacked, clone):
            matlab_source_only(record['files'], tree)
            check(files(tree) == record['files'], 'file inventory differs: '+str(tree))
            check(all(record[k]==v for k,v in receipt(tree,record['commit'],record['files']).items()),'receipt metadata mismatch')
            if record['targets']:
                verified(tree)
            else:
                check(args.target == 'source', 'source-only receipt requires III')
                verify_source(tree, only=True)
        args.out.mkdir(parents=True)
        for name, tree in [('zip', unpacked), ('clone', clone)]:
            subprocess.run([sys.executable,'-B',tree/'cmake/distribution/master.py','check','--receipt',
                            args.receipt.resolve(),*['--cmake-arg='+s for s in args.cmake_arg]],check=True)
            subprocess.run([sys.executable, '-B', tree/'cmake/distribution/routes.py',
                            args.target, args.out/name, '--root', tree,
                            *['--cmake-arg='+s for s in args.cmake_arg]], check=True)
    print('Local rehearsal' if args.local else 'Supplied artifacts', record['commit'], 'passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    pre = sub.add_parser('prepare')
    pre.add_argument('out', type=Path)
    pre.add_argument('--source-only', action='store_true')
    rehearsal=sub.add_parser('rehearse')
    rehearsal.add_argument('receipt',type=Path)
    rehearsal.add_argument('target')
    rehearsal.add_argument('out',type=Path)
    rehearsal.add_argument('--cmake-arg',action='append',default=[])
    post = sub.add_parser('receive')
    post.add_argument('receipt', type=Path)
    post.add_argument('zip', type=Path)
    post.add_argument('clone', type=Path)
    post.add_argument('target')
    post.add_argument('out', type=Path)
    post.add_argument('--cmake-arg', action='append', default=[])
    post.add_argument('--local', action='store_true')
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare(args.out.resolve(), args.source_only)
    elif args.action=='rehearse':
        rev=json.loads(args.receipt.read_bytes())['commit']
        with tempfile.TemporaryDirectory() as tmp:
            temp=Path(tmp).resolve()
            args.local=True
            args.clone=temp/'取得 clone'
            args.zip=temp/'取得 ZIP.zip'
            git(ROOT,'archive','--format=zip','--prefix=libis-master/','-o',str(args.zip),rev)
            git(ROOT,'-c','core.autocrlf=false','clone','--no-local','--no-checkout',str(ROOT),str(args.clone))
            git(args.clone,'-c','core.autocrlf=false','checkout','-B','master',rev)
            receive(args)
    else:
        receive(args)

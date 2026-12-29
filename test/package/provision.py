# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Run from the tested source revision. Optional input: release.py build output."""
from itertools import combinations
import os
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'cmake/distribution'))
from master import coverage, check, digest, verify_source, verified, validate


def reject(fn, *args):
    try:
        fn(*args)
    except (ValueError, OSError, KeyError):
        return
    raise AssertionError(str(fn))


def test(tmp):
    known = (root/'cmake/distribution/targets.txt').read_text().splitlines()
    for size in range(1, len(known)+1):
        for subset in combinations(known, size):
            names = list(subset)
            coverage(known, names, subset)
            reject(coverage, known, names, subset[1:])
            if size < len(known):
                reject(coverage, known, None, subset)
    reject(coverage, known, [], [])
    reject(coverage, known, ['unknown'], ['unknown'])
    print('All nonempty target subsets checked:', 2**len(known)-1)
    tree = tmp/'利用者 user tree'
    for name in ('src', 'include', 'cmake', 'samples'):
        shutil.copytree(root/name, tree/name, ignore=shutil.ignore_patterns('.#*', '__pycache__'))
    for name in ('LICENSE', 'NOTICE.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'THIRD-PARTY.md', 'CMakeLists.txt'):
        shutil.copyfile(root/name, tree/name)
    (tree/'lib').mkdir()
    verify_source(tree, only=True)
    for name in ('LICENSE', 'THIRD-PARTY.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'cmake/libisConfig.cmake',
                 'cmake/distribution/client/diagnose.c', 'samples/c/precision.c'):
        (tree/name).unlink()
        reject(verify_source, tree)
        shutil.copyfile(root/name, tree/name)
    tools = tree/'cmake/distribution'

    def run(tool, *args):
        subprocess.run([sys.executable, '-B', tools/(tool+'.py'), *args], check=True)

    flags = ['--cmake-arg=-GNinja']
    run('master', 'verify', '--source-only')
    run('routes', known[0], tmp/'III', '--when-available', *flags)
    # Compile the two literal README snippets together as an independent consumer.
    project = tmp/'own'
    project.mkdir()
    code = (root/'README.md').read_text().split('```c\n', 1)[1].split('```', 1)[0]
    config = (root/'cmake/distribution/MASTER.md').read_text().split('```cmake\n', 1)[1].split('```', 1)[0]
    (project/'main.c').write_text(code)
    (project/'CMakeLists.txt').write_text(config)
    build = project/'app'
    subprocess.run(['cmake', '-S', project, '-B', build, '-G', 'Ninja',
                    '-Dlibis_DIR='+str(tmp/'III/installed/lib/cmake/libis')], check=True)
    subprocess.run(['cmake', '--build', build], check=True)
    exe = build/('my_calculation.exe' if os.name == 'nt' else 'my_calculation')
    check(subprocess.check_output([exe], text=True).strip() == 'difference = 1', 'README example')
    print('README program passed')
    if len(sys.argv) == 1:
        return
    folder = Path(sys.argv[1])
    report = json.loads((folder/'report.json').read_bytes())
    check(report['status'] == 'passed' and report['tests'] ==
          {'share/libis/samples': 7, 'client': 2, 'regression': 17}, 'test evidence')
    target = report['target']
    lib = tree/'lib'
    shutil.copytree(folder/'kit', lib, dirs_exist_ok=True)
    shutil.copytree(root/'test', tree/'test')
    archive, = (lib/'dist').glob('*.zip')
    with ZipFile(archive) as z:
        info = json.loads(z.read('BUILD.json'))
    check(info['target'] == target and report['manifest'] == digest(lib/'SHA256SUMS')
          and report['source'] == info['source'], 'wrong kit')
    row = dict(info, archive_sha256=info['sha256'], zip_sha256=digest(archive),
               environment=report['scope'], status='passed',
               tests=dict(samples=7, client=2, regression=17))
    (lib/'TESTS.json').write_text(json.dumps(dict(manifest_sha256=report['manifest'],
                                                targets={target: row})))
    reject(validate, tree)
    # This is a delivered subset, not the development registry.
    from candidate import META, snapshot, write
    plan = json.loads((tree/META).read_bytes())
    plan.update(source=info['source'], c=[target])
    write(tree/META, plan)
    inputs = {p.relative_to(tree).as_posix(): digest(p)
              for folder in ('src', 'include', 'cmake')
              for p in (tree/folder).rglob('*') if p.is_file()}
    inputs['CMakeLists.txt'] = digest(tree/'CMakeLists.txt')
    write(tree/'INPUTS.json', inputs)
    run('master', 'inventory', '--available', target)
    write(tree/'DELIVERY.json', dict(schema=1, source=info['source'], files=snapshot(tree)))
    run('master', 'verify')
    run('routes', target, tmp/'partial', '--when-available', *flags)
    run('summary', tmp/'partial/routes.json', '--output', tmp/'aggregate.json')
    archive.unlink()
    reject(verified, tree)
    print('Partial kit passed I/II/III; missing ZIP rejected')


with tempfile.TemporaryDirectory() as folder:
    test(Path(folder))

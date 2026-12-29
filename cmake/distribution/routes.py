# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise a declared build target, or III alone without lib/."""
import argparse
import os
import json
from pathlib import Path
import shutil
import subprocess
from master import direct, starter, ROOT, check, digest, example, install, verified, build_source, headers, source_id, verify_source, doctor, windows_dlls


def test(args):
    root = args.root.resolve()
    out = args.out.resolve()
    check(root != out and root not in out.parents, 'use a new work directory outside source')
    only = args.target == 'source'
    if not only:
        if args.when_available and not (root/'lib/MASTER.json').exists():
            verify_source(root, only=True)
            available = {}
        else:
            available = verified(root)
        if args.when_available and args.target not in available:
            print('Not supplied: testing source only', args.target)
            only = True
            args.target = 'source'
        else:
            check(args.target in available, 'not supplied: '+args.target)
            binary = available[args.target]
    out.mkdir(parents=True)
    src = out/'checkout'
    for name in ('src', 'cmake', 'samples', 'include', 'test', 'lib'):
        if only and (name in ('test', 'lib') or not (root/name).exists()):
            continue
        shutil.copytree(root/name, src/name,
                        ignore=shutil.ignore_patterns('.#*', '__pycache__', '.DS_Store', 'Thumbs.db', 'desktop.ini'))
    for name in ('CMakeLists.txt', 'LICENSE', 'NOTICE.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'THIRD-PARTY.md'):
        shutil.copyfile(root/name, src/name)
    for name in ('DELIVERY.json','INPUTS.json'):
        if (root/name).is_file():
            shutil.copyfile(root/name,src/name)
    project = out/'my project'
    starter(src, project)
    flags = [*args.cmake_arg, '-DCMAKE_BUILD_TYPE=Release', '-DBUILD_SHARED_LIBS=OFF',
             '-DCMAKE_PROJECT_INCLUDE='+(project/'Toolchain.cmake').as_posix()]
    if not only:
        flags.append('-DLIBIS_EXPECTED='+args.target)
    result = {}
    tools = set()

    def client(route, include, archive, *options):
        folder = out/route
        if not options:
            options = ['-DLIBIS_ARCHIVE='+str(archive), '-DLIBIS_INCLUDE='+str(include)]
        subprocess.run(['cmake', '-S', project, '-B', folder, *flags, *options], check=True)
        tools.add((folder/'toolchain.txt').read_text())
        subprocess.run(['cmake', '--build', folder, '--config', 'Release', '--parallel', '4'], check=True)
        if os.name == 'nt' and not args.cross:
            for name in ('example.exe', 'diagnose.exe'):
                exe = folder/'Release'/name
                windows_dlls(exe if exe.exists() else folder/name)
        row = dict(archive_sha256=digest(archive))
        if args.cross:
            for exe in ('example', 'diagnose'):
                dest = out/(('run-' if exe == 'example' else 'diag-')+route)
                shutil.copyfile(folder/exe, dest)
                row[('exe' if exe == 'example' else 'diag')+'_sha256'] = digest(dest)
            row['status'] = 'linked'
        else:
            subprocess.run(['ctest', '--test-dir', folder, '-C', 'Release', '--no-tests=error', '-V'], check=True)
            if route in ('I','II'):
                direct(args.target,include,archive,project/'main.c',folder,args.cmake_arg)
                row['direct']='passed'
            row['status'] = 'passed'
        result[route] = row

    if not only:
        client('I', src/'include', src/binary.relative_to(root))
        prefix = out/'copy'
        install(src, args.target, out/'コピー 前')
        (out/'コピー 前').rename(prefix)
        doctor(prefix)
    installed = out/'installed'
    build_source(src, out/'build', out/'導入 前', flags)
    (out/'導入 前').rename(installed)
    doctor(installed)
    tools.add((out/'build/toolchain.txt').read_text())
    shutil.rmtree(src)  # disposable copy only
    if not only:
        check(headers(prefix/'include') == headers(root/'include'), 'header mismatch')
        client('II', prefix/'include', prefix/'lib'/binary.name)
        check(result['I']['archive_sha256'] == result['II']['archive_sha256'], 'wrong copy')
    archive, = [p for p in (installed/'lib').iterdir() if p.name in ('libis.a', 'libis.lib')]
    client('III', installed/'include', archive, '-DLIBIS_PREFIX='+str(installed))
    if not args.cross:
        import sys
        for where in ([installed] if only else [prefix,installed]):
            subprocess.run([sys.executable,'-B',where/'diagnostic/selftest.py',*args.cmake_arg],check=True)
    check(len(tools) == 1, 'toolchain changed between configurations')
    target, compiler, cpu, system = tools.pop().splitlines()
    report = dict(target=args.target, detected=target, compiler=compiler, cpu=cpu,
                  system=system, routes=result,
                  inventory=source_id(root) if only else digest(root/'lib/MASTER.json'))
    (out/'routes.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('ROUTES', json.dumps(report))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target', choices=['source']+(ROOT/'cmake/distribution/targets.txt').read_text().splitlines())
    parser.add_argument('out', type=Path)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--cmake-arg', action='append', default=[])
    parser.add_argument('--when-available', action='store_true', help='run III alone for an intentionally omitted target')
    parser.add_argument('--cross', action='store_true', help='Linux cross-link only')
    test(parser.parse_args())

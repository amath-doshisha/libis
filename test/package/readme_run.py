# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise offline README blocks with a fixed command allowlist."""
import argparse
import json
import re
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/"cmake/distribution"))
from selftest import diagnostic_workspace
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--cmake-arg',action='append',default=[])
p.add_argument('--target')
p.add_argument('--inputs-only',action='store_true',
               help='check documented source inputs without configuring or building')
p.add_argument('--previous-prefix',type=Path)
p.add_argument('--prefix',type=Path)
args=p.parse_args()
def lines(path):
    return [line for block in re.findall(r'```sh\n(.*?)\n```',path.read_text(encoding='utf-8'),re.S)
            for line in block.splitlines()]
def run(command,cwd=root,expected=None):
    print(command,flush=True)
    result=subprocess.run(command,cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                          text=True,encoding="utf-8",errors="backslashreplace")
    print(result.stdout)
    result.check_returncode()
    if expected and expected not in result.stdout:
        raise ValueError(expected)
def check_configurations(text):
    """Check the documented commands without invoking a compiler or shell."""
    roots = ['-DGMP_ROOT=$GMP_ROOT', '-DMPFR_ROOT=$MPFR_ROOT']
    release = ['-DCMAKE_BUILD_TYPE=Release']
    ninja = ['-G', 'Ninja']
    windows = ['-A', 'x64', '-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake']
    apple = ninja + roots + release
    make = ['-G', 'Unix Makefiles'] + roots + release
    xcode = ['-G', 'Xcode'] + roots
    probe = text.split('<a id="step-4"></a>', 1)[1].split('<a id="step-5"></a>', 1)[0]
    table, sep, _ = probe.partition('python3 -B cmake/distribution/master.py detect --source')
    rows = re.findall(r'^\|([^|]+)\|`([^`]+)`\|$', table, re.M)
    expected_probes = [
        ('macOS Ninja, Linux, MSYS2', ['-G' + ninja[1]]),
        ('macOS Make', ['-G' + make[1]]),
        ('macOS Xcode', ['-G' + xcode[1]]),
        ('MSVC PowerShell', ['-A' + windows[1], windows[2]]),
    ]
    if not sep or [(name.replace("、", ", "), shlex.split(args)) for name, args in rows if '--cmake-arg=' in args] != [
            (name, ['--cmake-arg=' + arg for arg in args]) for name, args in expected_probes]:
        raise ValueError('Check detect --source options against the build toolchains')
    clients = [ninja + release, apple, make, xcode, windows]
    for step, source, dest, expected in [
            ('5-1', '.', 'build', [ninja + release + roots, ninja + release, windows, make[:2] + release + roots]),
            ('6-3', 'work', 'work/build', clients),
            ('6-4', '$PWD/out/share/libis/samples', 'examples', clients)]:
        section = text.split(f'<a id="step-{step}"></a>', 1)[1].split('<a id="step-', 1)[0]
        commands = re.findall(r'^```(sh|powershell)\n(cmake -S [^\n]+)\n```', section, re.M)
        prefix = [] if source == '.' else ['-DCMAKE_PREFIX_PATH=$PWD/out']
        wanted = [('powershell' if opts == windows else 'sh',
                   ['cmake', '-S', source, '-B', dest] + opts + prefix) for opts in expected]
        if [(lang, shlex.split(line)) for lang, line in commands] != wanted:
            raise ValueError(f'Check README generator, toolchain and prefix in {step}')
        if not re.search(rf'^ctest --test-dir {dest} .*--no-tests=error$', text, re.M):
            raise ValueError(f'Missing CTest guard for {dest}')


for name in ('README.md', 'README.ja.md'):
    check_configurations((root / name).read_text(encoding='utf-8'))

intro=lines(root/'README.md')
base='python3 -B cmake/distribution/master.py '
def documented(source,suffix):
    return [sys.executable,*source[source.index(base+suffix)].split()[1:]]
flags=['--cmake-arg='+v for v in args.cmake_arg]
if args.inputs_only and (args.target or args.prefix or args.previous_prefix or flags):
    p.error('--inputs-only must be used alone')
plan=json.loads((root/'cmake/distribution/selection.json').read_bytes())
development=plan['source']=='HEAD'
if not development:
    run(documented(intro,'check --files'),expected='FILES OK')
elif (root/'DELIVERY.json').exists() or (root/'INPUTS.json').exists():
    raise ValueError('Unexpected delivery metadata in development checkout')
if not args.inputs_only and (not development or args.target not in (None,'source')):
    run(documented(intro,'check')+flags,expected='source inputs OK')
run(documented(intro,'verify --source'),expected='source inputs OK')
if args.inputs_only:
    print('README source inputs PASS')
    sys.exit(0)
run(documented(intro,'detect --source')+flags,expected='III:')
with diagnostic_workspace() as tmp:
    if args.target and args.target!='source':
        command=documented(lines(root/'cmake/distribution/MASTER.md'),'direct TARGET ../my_program_build')
        run([*command[:-2],args.target,Path(tmp)/'direct',*flags],expected='difference = 1')
        guide=(root/'cmake/distribution/MASTER.md').read_text(encoding='utf-8')
        copy=Path(tmp)/'copy'
        if os.name=='nt' and args.target.endswith(('/msvc','/clang-cl')):
            line='python -B $tool copy $target "$work/copy"'
            if line not in guide.splitlines():
                raise ValueError('review PowerShell copy command')
            ps=shutil.which('pwsh') or shutil.which('powershell')
            if not ps:
                raise SystemExit('PowerShell unavailable')
            os.environ.update(LIBIS_WORK=tmp,LIBIS_TARGET=args.target)
            run([ps,'-NoProfile','-Command',
                 '$tool="cmake/distribution/master.py";$target=$env:LIBIS_TARGET;$work=$env:LIBIS_WORK;'+line+';exit $LASTEXITCODE'])
        else:
            if 'python3 -B "$tool" copy "$target" "$work/copy" &&' not in guide.splitlines():
                raise ValueError('review copy command')
            run([*command[:-3],'copy',args.target,copy])
        run([*command[:-2],args.target,Path(tmp)/'direct2','--prefix',copy,*flags],expected='difference = 1')
        run([*command[:-3],'doctor',copy],expected='II')
        new=Path(tmp)/'updated'
        run([*command[:-3],'copy',args.target,new])
        run([*command[:-3],'doctor',new],expected='II')
        if args.previous_prefix:
            previous=args.previous_prefix.resolve()
            run([*command[:-3],'doctor',previous],expected='II')
            def revision(folder):
                info=json.loads((folder/'libis-info.json').read_bytes())
                if info['target']!=args.target:
                    raise ValueError('wrong update target')
                return info['source']
            if revision(previous)==revision(new):
                raise ValueError('expected a different previous revision')
            copy.rename(Path(tmp)/'current')
            shutil.copytree(previous,copy)
            run([*command[:-2],args.target,Path(tmp)/'previous','--prefix',copy,*flags],expected='difference = 1')
            print('UPDATE FROM',revision(copy),'TO',revision(new))
        else:
            print('SAME REVISION REINSTALL')
        old=Path(tmp)/'backup'
        copy.rename(old)
        try:
            new.rename(copy)
            run([*command[:-2],args.target,Path(tmp)/'relinked','--prefix',copy,*flags],expected='difference = 1')
        finally:
            if copy.exists():
                copy.rename(new)
            old.rename(copy)
        run([*command[:-3],'doctor',copy],expected='II')
        run([*command[:-2],args.target,Path(tmp)/'restored','--prefix',copy,*flags],expected='difference = 1')
        print('ROLLBACK PASS',args.target)
    if args.prefix:
        project=Path(tmp)/'project'
        run([sys.executable,'-B','cmake/distribution/master.py','starter',project])
        commands=lines(project/'README.md')
        if commands!=['cmake -S . -B build -DLIBIS_PREFIX=/absolute/path/to/III -DCMAKE_BUILD_TYPE=Release',
                      'cmake --build build --config Release','ctest --test-dir build -C Release -V']:
            raise ValueError('Review starter README commands')
        for i,line in enumerate(commands):
            command=[v.replace('/absolute/path/to/III',str(args.prefix.resolve())) for v in line.split()]
            run(command+(args.cmake_arg if not i else []),project,'difference = 1' if i==2 else None)
        detected=(project/'build/toolchain.txt').read_text().splitlines()[0]
        print('README PLATFORM',detected)

print('README PASS',args.target)

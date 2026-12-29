# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Source-tree MATLAB launcher. All workers run outside the checkout."""
import argparse
from contextlib import contextmanager, ExitStack
import hashlib
import json
import logging
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import stat
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def detect():
    host = platform.system()
    cpu = platform.machine().lower()
    if host == 'Linux':
        return 'linux'
    if host == 'Darwin':
        if shutil.which('brew'):
            if (Path.home()/'local/include/gmp.h').exists():
                raise ValueError('Select macos or macos-brew explicitly.')
            return 'macos-brew'
        return 'macos'
    if host == 'Windows' and cpu in ('amd64', 'x86_64'):
        shell = os.getenv('MSYSTEM', '').lower()
        if shell in ('ucrt64', 'clang64'):
            return 'windows-'+shell
        if not shell and shutil.which('cl'):
            return 'windows-msvc'
    raise ValueError(f'Select a profile explicitly for {host} {cpu}.')


def parse(argv, *, defer_detection=False):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('profile', nargs='?', default='auto', choices=['auto']+sorted(p.stem for p in (HERE/'profiles').glob('*.json')))
    parser.add_argument('action', choices='build start enable copy install disable status uninstall setup update'.split())
    modes = parser.add_mutually_exclusive_group()
    for mode in ('gui', 'console', 'batch'):
        modes.add_argument('--'+mode, dest='mode', action='store_const', const=mode)
    parser.set_defaults(mode='batch')
    parser.add_argument('--dest', type=Path)
    parser.add_argument('--release', default=os.getenv('LIBIS_MATLAB_STABLE', ''))
    parser.add_argument('--matlab', default=os.getenv('MATLAB_APP', 'matlab'))
    plans = parser.add_mutually_exclusive_group()
    plans.add_argument('--dry-run', action='store_true')
    plans.add_argument('--check', action='store_true')
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args(argv)
    if args.profile == 'auto' and (args.dry_run or (not defer_detection and args.action not in ('update', 'uninstall'))):
        args.profile = detect()
    if args.dest and (any(c in str(args.dest) for c in ('\r', '\n', os.pathsep))
                      or not args.dest.is_absolute() or args.action not in
                      ('copy', 'install', 'setup', 'start', 'uninstall', 'enable', 'update')):
        parser.error('Use an absolute destination with a supported action.')
    if (args.release or args.action in ('build', 'setup', 'update')) and not re.fullmatch(r'R20[0-9]{2}[ab]', args.release):
        parser.error('Pass --release with the latest stable release you verified.')
    if not args.dry_run and args.dest and args.action in ('enable', 'start'):
        args.dest = args.dest.resolve(strict=True)
    return args


def environment(args):
    spec = json.loads((HERE/'profiles'/(args.profile+'.json')).read_text())
    if platform.system() != spec['host']:
        raise ValueError('Wrong platform for '+args.profile)
    exe = Path(args.matlab)
    if exe.suffix == '.app':
        exe = exe/'bin'/'matlab'
    matlab = shutil.which(str(exe))
    if not matlab and args.matlab == 'matlab' and spec['host'] == 'Darwin':
        choices = list(Path('/Applications').glob('MATLAB_*.app/bin/matlab'))
        if args.release:
            choices = [p for p in choices if p.parents[1].name == 'MATLAB_'+args.release+'.app']
        if len(choices) == 1:
            matlab = shutil.which(str(choices[0]))
    if not matlab:
        raise ValueError('Specify --matlab with the full MATLAB executable path.')
    args.matlab = os.path.abspath(matlab)
    options = {}
    if args.action not in ('build', 'setup', 'update'):
        return options
    options['Generator'] = spec['generator']
    if args.profile == 'macos':
        os.environ['PATH'] += os.pathsep+'/Applications/CMake.app/Contents/bin'
    if spec.get('shell') and os.getenv('MSYSTEM') != spec['shell']:
        raise ValueError('Use the '+spec['shell']+' shell.')
    for tool in spec['tools']:
        if not shutil.which(tool):
            raise ValueError('Missing tool: '+tool)
    if 'compiler' in spec:
        options['CMAKE_C_COMPILER'] = shutil.which(spec['compiler'])
    if args.profile == 'windows-msvc':
        base = os.getenv('VCPKG_ROOT')
        if not base or not (Path(base)/'scripts/buildsystems/vcpkg.cmake').is_file():
            raise ValueError('Set VCPKG_ROOT in Developer PowerShell.')
        options.update(CMAKE_TOOLCHAIN_FILE=str(Path(base)/'scripts/buildsystems/vcpkg.cmake'),
                       VCPKG_TARGET_TRIPLET='x64-windows')
    for lib in ('gmp', 'mpfr'):
        key = lib.upper()+'_ROOT'
        value = os.getenv(key)
        if spec.get('shell') and os.getenv('MSYSTEM_PREFIX'):
            value = subprocess.check_output(['cygpath', '-am', os.environ['MSYSTEM_PREFIX']],
                                            text=True).strip()
        if not value and args.profile == 'macos-brew':
            value = subprocess.check_output(['brew', '--prefix', lib], text=True).strip()
        if not value and args.profile == 'macos':
            value = str(Path.home()/'local')
        if value and args.profile != 'windows-msvc':
            if not Path(value).is_absolute() or not Path(value).is_dir():
                raise ValueError('Check '+key)
            options[key] = value
    return options


def await_gui(process, result, timeout=120, mode='gui'):
    deadline = time.monotonic()+timeout
    while not result.exists():
        code = process.poll()
        if code:
            raise ValueError(f'MATLAB launcher exited with {code}.')
        if time.monotonic() >= deadline:
            raise ValueError(mode+' initialization timed out. Inspect MATLAB before retrying.')
        time.sleep(0.2)
    response = json.loads(result.read_text(encoding='utf-8'))
    if isinstance(response, dict) and 'failure' in response:
        raise ValueError(f"MATLAB {mode}: {response['failure']}")
    if not isinstance(response, dict) or not all(response.get(k) for k in ('release', 'arch')):
        raise ValueError('Invalid MATLAB initialization response.')
    logging.info('%s ready %s %s', mode, response['release'], response['arch'])


def worker(args, operation, root=ROOT, interactive=False):
    previous = getattr(args, 'phase', 'operation')
    args.phase = operation
    started = time.monotonic()
    try:
        result = launch(args, operation, root, interactive)
    except BaseException:
        logging.error('failed %s after %.3fs', operation, time.monotonic()-started)
        raise
    logging.info('finished %s in %.3fs', operation, time.monotonic()-started)
    args.phase = previous
    return result


def launch(args, operation, root, interactive):
    logging.info('worker %s interactive=%s', operation, interactive)
    env = os.environ.copy()
    env['LIBIS_SKIP_STARTUP'] = '1' if operation in ('build', 'check', 'start', 'copy', 'probe') else '0'
    env['LIBIS_WORKER'] = str(HERE)
    env.pop('LIBIS_MATLAB_COMMAND', None)
    # Keep the base workspace free of temporary variables in interactive sessions.
    command = ("if any(strcmp(strsplit(path,pathsep),getenv('LIBIS_WORKER'))), "
               "libis_dispatch(false); else, addpath(getenv('LIBIS_WORKER')); "
               "libis_dispatch(true); end")
    flags = ['-wait'] if os.name == 'nt' else []
    with tempfile.TemporaryDirectory() as tmp:
        result = Path(tmp)/'result.json'
        request = dict(operation=operation, destination=str(args.dest or ''),
                       root=str(root), options=args.options, release=args.release,
                       result=str(result))
        env['LIBIS_REQUEST'] = json.dumps(request, ensure_ascii=False)
        headless = '-noFigureWindows' if os.name == 'nt' else '-nodisplay'
        cmd = [args.matlab, *flags, '-sd', tmp, headless, '-batch', command]
        if interactive:
            cmd = [args.matlab, '-sd', str(root), '-r', command]
            if args.mode == 'console':
                cmd = [args.matlab, *flags, '-nodesktop', *cmd[1:]]
            process = subprocess.Popen(cmd, env=env, cwd=root)
            await_gui(process, result, mode=args.mode)
            if args.mode == 'console':
                code = process.wait()
                if code:
                    raise subprocess.CalledProcessError(code, cmd)
            return
        try:
            subprocess.run(cmd, env=env, cwd=tmp, check=True)
        except subprocess.CalledProcessError:
            if result.exists():
                detail = json.loads(result.read_text(encoding='utf-8')).get('failure')
                if detail:
                    raise ValueError(detail) from None
            raise
        info = json.loads(result.read_text(encoding='utf-8'))
        logging.info('passed %s %s %s', operation, info['release'], info['arch'])
        return info


BEGIN = '% libis begin'
END = '% libis end'


def personal(info):
    paths = [Path(p) for p in info['userpath'].split(os.pathsep) if p]
    if len(paths) != 1 or not paths[0].is_absolute() or not paths[0].is_dir():
        raise ValueError('Need one existing personal userpath.')
    folder = paths[0].resolve()
    if (hasattr(folder.stat(), 'st_uid') and hasattr(os, 'getuid') and folder.stat().st_uid != os.getuid()):
        raise ValueError('Expected a personal directory.')
    if folder.is_relative_to(ROOT) or not folder.is_relative_to(Path.home().resolve()):
        raise ValueError('Use a personal userpath under your home outside libis.')
    return folder


def startup(info):
    p = personal(info)/'startup.m'
    hits = info['startups']
    if isinstance(hits, str):
        hits = [hits] if hits else []
    if (p.is_symlink() or len(hits) > 1 or any(Path(h).resolve() != p for h in hits)
            or any(p.with_suffix(s).exists() for s in ('.p', '.mlx'))
            or (p.exists() and (not p.is_file() or p.stat().st_nlink != 1))):
        raise ValueError('Conflicting startup files. Review which startup -all.')
    startup_attributes(p)
    return p


def managed_block(lines):
    """Return the exact span and installation path of one valid managed block."""
    marks = []
    comment = False
    for index, raw in enumerate(lines):
        line = raw.strip()
        if line == '%{':
            if comment:
                raise ValueError('Review nested startup comments manually.')
            comment = True
        elif line == '%}':
            if not comment:
                raise ValueError('Review unmatched startup comment.')
            comment = False
        elif not comment and line in (BEGIN, END):
            marks.append(index)
    if comment:
        raise ValueError('Review unclosed startup comment.')
    if not marks:
        return None
    if len(marks) != 2 or marks[1]-marks[0] != 6:
        raise ValueError('Review existing manual or damaged libis block.')
    block = [line.strip() for line in lines[marks[0]:marks[1]+1]]
    match = re.fullmatch(r"addpath\('((?:[^']|'')+)'\);", block[3])
    if (block[0] != BEGIN or block[6] != END or not match
            or block[1] not in ('% managed by libis automation',
                                '% managed by libis automation new', '% managed by libis automation newline')
            or block[2] != "if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1')"
            or block[4:6] != ["libis_setup('local','R2018a');", 'end']):
        raise ValueError('Modified startup block. Review it manually.')
    base = Path(match[1].replace("''", "'"))
    if not base.is_absolute() or base.parts[-2:] != ('matlab', 'bin'):
        raise ValueError('Invalid startup directory.')
    return marks, block, base


def edit(data, root, created=False):
    bom = b'\xef\xbb\xbf' if data.startswith(b'\xef\xbb\xbf') else b''
    text = data[len(bom):].decode('utf-8')
    lines = text.splitlines(keepends=True)
    managed = managed_block(lines)
    if managed:
        marks, block, _ = managed
        created = block[1].endswith(' new')
        if block[1].endswith(' newline') and marks[0] and marks[1] == len(lines)-1:
            i = marks[0]-1
            lines[i] = lines[i].rstrip('\r\n')
        del lines[marks[0]:marks[1]+1]
    text = ''.join(lines)
    if root is not None:
        if references_setup(text):
            raise ValueError('Review existing startup configuration.')
        base = str(root/'matlab'/'bin')
        if any(c in base for c in ('\r', '\n', os.pathsep)):
            raise ValueError('Invalid MATLAB path.')
        nl = '\r\n' if '\r\n' in text else '\n'
        suffix = ' new' if created and not text else ''
        if text and not text.endswith(('\n', '\r')):
            text += nl
            suffix = ' newline'
        text += nl.join([BEGIN, '% managed by libis automation'+suffix,
                         "if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1')",
                         "    addpath('"+base.replace("'", "''")+"');",
                         "    libis_setup('local','R2018a');", 'end', END, ''])
    return bom + text.encode('utf-8')


def startup_attributes(path):
    """Only replace ordinary personal files with reproducible permissions."""
    issue = 'Cannot preserve startup permissions. Use manual setup: '+str(path)
    if not os.access(path.parent, os.W_OK):
        raise ValueError(issue)
    if not path.exists():
        return
    attrs = path.stat()
    if (path.is_symlink() or not path.is_file() or attrs.st_nlink != 1
            or not attrs.st_mode & 0o222 or not os.access(path, os.W_OK)
            or getattr(attrs, 'st_flags', 0) or attrs.st_mode & 0o7000):
        raise ValueError(issue)
    try:
        if os.name == 'nt':
            # Only inherited access rules can be reproduced by a sibling temp file.
            script = ("$ErrorActionPreference='Stop'; $a=Get-Acl -LiteralPath $env:LIBIS_ACL_FILE; "
                      "if ($a.GetOwner([System.Security.Principal.SecurityIdentifier]).Value "
                      "-ne [System.Security.Principal.WindowsIdentity]::GetCurrent().User.Value) {exit 42}; "
                      "if ($a.AreAccessRulesProtected -or ($a.Access | Where-Object {!$_.IsInherited})) "
                      "{exit 1}; $a.Sddl")
            if attrs.st_file_attributes & ~0xA0:
                raise ValueError(issue)
            return subprocess.check_output(['powershell.exe', '-NoProfile', '-NonInteractive',
                                            '-Command', script], env=dict(os.environ, LIBIS_ACL_FILE=str(path)))
        if attrs.st_uid != os.getuid() or attrs.st_gid not in [os.getegid(), *os.getgroups()]:
            raise ValueError(issue)
        if sys.platform == 'darwin':
            if len(subprocess.check_output(['/bin/ls', '-led', str(path)]).splitlines()) != 1:
                raise ValueError(issue)
        elif sys.platform.startswith('linux'):
            if any(x.startswith(('system.', 'security.', 'trusted.')) for x in os.listxattr(path)):
                raise ValueError(issue)
        else:
            raise ValueError(issue)
    except subprocess.CalledProcessError as error:
        if os.name == 'nt' and error.returncode == 42:
            raise ValueError('Windows file owner differs from the running account. '
                             'Run setup as the file owner. '+issue) from error
        raise ValueError(issue) from error
    except OSError as error:
        raise ValueError(issue) from error


def replace(path, before, after):
    is_startup = path.name == 'startup.m'
    permissions = startup_attributes(path) if is_startup else None
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
        temp = Path(out.name)
        out.write(after)
    try:
        if path.is_symlink() or (path.read_bytes() if path.exists() else None) != before:
            raise ValueError('File changed during setup: '+str(path))
        if before is not None:
            original = path.stat()
            if hasattr(os, 'getuid'):
                if original.st_uid != os.getuid():
                    raise ValueError('Refusing to replace another owner’s file.')
                if temp.stat().st_gid != original.st_gid:
                    os.chown(temp, -1, original.st_gid)
            if not os.access(path, os.W_OK) or not original.st_mode & 0o222:
                raise ValueError('Read-only file: '+str(path))
            shutil.copystat(path, temp)
            if stat.S_IMODE(temp.stat().st_mode) != stat.S_IMODE(original.st_mode):
                raise ValueError('Cannot preserve file mode.')
        if is_startup and permissions != startup_attributes(temp) and before is not None:
            raise ValueError('Different startup ACL. Use manual setup.')
        if path.is_symlink() or (path.read_bytes() if path.exists() else None) != before:
            raise ValueError('File changed before replacement: '+str(path))
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def configure(args, info, root, checkpoint=None, snapshot=None):
    if args is not None:
        args.phase = 'startup file'
    path = startup(info)
    logging.info('startup %s', path)
    before = path.read_bytes() if path.exists() else None
    after = edit(before or b'', root, before is None)
    if snapshot is not None and snapshot != dict(path=str(path), before=fingerprint(before),
                                                 after=fingerprint(after)):
        raise ValueError('Startup changed before registration. Inspect startup.m and the pending record.')
    backup_name = None
    if after != (before or b''):
        if before is not None:
            with tempfile.NamedTemporaryFile(prefix='startup-', suffix='.bak',
                                             dir=path.parent, delete=False) as backup:
                backup.write(before)
                logging.info('startup backup %s', backup.name)
                print('Backup:', backup.name)
                backup_name = backup.name
        if checkpoint:
            checkpoint('registering', backup=backup_name)
        replace(path, before, after)
    try:
        if checkpoint:
            checkpoint('registered')
        if root:
            worker(args, 'verify', root)
        else:
            worker(args, 'disabled')
            if (not after and before and b'% managed by libis automation new' in before
                    and not path.is_symlink() and path.read_bytes() == after):
                path.unlink()
    except BaseException:
        if after != (before or b''):
            if args is not None:
                failure_phase = args.phase
                args.phase = 'startup recovery'
            logging.info('restoring startup %s', path)
            if checkpoint:
                # A rollback is another write between the same two snapshots.
                # Do not authorize a retry over a user's independent restoration.
                if startup(info) != path or not path.exists() or path.read_bytes() != after:
                    raise ValueError('Startup changed during validation. Review it manually.')
                checkpoint('registering')
            if before is not None:
                replace(path, after, before)
            elif not path.is_symlink() and path.read_bytes() == after:
                path.unlink()
            else:
                raise ValueError('Startup changed during validation. Review it manually.')
            if checkpoint:
                checkpoint('receipt', backup=None)
            logging.info('startup restored %s', path)
            if args is not None:
                args.phase = failure_phase
        raise


def new_destination(dest):
    pending = receipt(dest.resolve()).with_suffix('.pending')
    if pending.exists() and (dest.exists() or dest.is_symlink()):
        raise ValueError('Interrupted copy. Inspect '+str(pending))
    if (not dest.parent.is_dir() or not os.access(dest.parent, os.W_OK)
            or dest.exists() or dest.is_symlink() or dest.resolve().is_relative_to(ROOT)):
        raise ValueError('Use a new directory outside libis with an existing writable parent.')
    dest = dest.resolve()
    record = receipt(dest)
    pending = record.with_suffix('.pending')
    if pending.is_symlink() or (pending.exists() and pending.read_bytes() != os.fsencode(dest)):
        raise ValueError('Interrupted copy. Inspect '+str(pending))
    if record.exists() or record.is_symlink():
        raise ValueError('An installation receipt already exists.')
    return dest


def fingerprint(data):
    return None if data is None else hashlib.sha256(data).hexdigest()


def startup_snapshot(info, dest):
    path = startup(info)
    before = path.read_bytes() if path.exists() else None
    after = edit(before or b'', dest, before is None)
    return dict(path=str(path), before=fingerprint(before), after=fingerprint(after))


def read_install_state(saved, args, info, dest, pending):
    """Validate the whole journal before using any of its fields for recovery."""
    def require(valid):
        if not valid:
            raise ValueError('invalid field')

    def unique(pairs):
        fields = dict(pairs)
        require(len(fields) == len(pairs))
        return fields

    def digest(value):
        return isinstance(value, str) and re.fullmatch('[0-9a-f]{64}', value)

    try:
        state = json.loads(saved, object_pairs_hook=unique)
        require(isinstance(state, dict) and set(state) == {
            'operation', 'source', 'destination', 'release', 'arch', 'requested',
            'phase', 'files', 'startup', 'backup'})
        require(state['operation'] == args.action and args.action in ('copy', 'install', 'setup'))
        require(state['source'] == str(ROOT) and state['destination'] == str(dest))
        for key in ('release', 'arch'):
            require(isinstance(state[key], str) and state[key] and state[key] == info[key])
        require(isinstance(state['requested'], str) and state['requested'] == args.release)

        phase = state['phase']
        require(phase in ('building', 'copying', 'copied', 'receipt', 'registering',
                          'registered', 'verified'))
        require(phase != 'building' or args.action == 'setup')
        files = state['files']
        require(isinstance(files, dict) and bool(files) == (phase not in ('building', 'copying')))
        for name, value in files.items():
            path = Path(name)
            require(path.parts and not path.anchor and '..' not in path.parts
                    and str(path) == name and '\0' not in name)
            require(isinstance(value, str) and (value == 'dir' or digest(value)
                    or (value.startswith('link:') and len(value) > 5 and '\0' not in value)))

        settings, backup = state['startup'], state['backup']
        if args.action == 'copy':
            require(settings is None and backup is None and phase not in ('registering', 'registered'))
        else:
            require(isinstance(settings, dict) and set(settings) == {'path', 'before', 'after'})
            path = startup(info)
            require(settings['path'] == str(path))
            before, after = settings['before'], settings['after']
            require((before is None or digest(before)) and digest(after))
            writing = phase in ('registering', 'registered', 'verified')
            require(phase != 'registering' or before != after)
            if writing and before is not None and before != after:
                require(isinstance(backup, str))
                original = Path(backup)
                require(original.parent == path.parent and original.match('startup-*.bak')
                        and not original.is_symlink() and original.is_file())
                data = original.read_bytes()
                require(fingerprint(data) == before and fingerprint(edit(data, dest)) == after)
            else:
                require(backup is None)
                if before is None:
                    require(fingerprint(edit(b'', dest, True)) == after)
        return state
    except (ValueError, TypeError, OSError, RecursionError, OverflowError) as error:
        raise ValueError(
            f'Interrupted copy: invalid or incompatible installation record {pending}. '
            f'Recovery stopped. Preserve {dest}, startup.m and the record. '
            'Check the original command, environment and backup before retrying. '
            '中断記録の破損または条件の不一致により復旧を停止しました。'
            'コピー、startup.m、中断記録を保管し、元の実行条件とバックアップを確認してください。'
        ) from error


def copy_runtime(args, info):
    """Keep the journal through the final independent MATLAB check."""
    args.phase = 'copy destination'
    target = args.dest or personal(info)/'libis'
    if target.is_symlink():
        raise ValueError('Use a real destination directory.')
    args.dest = dest = target.resolve()
    if dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest):
        raise ValueError('Choose a separate runtime directory.')
    logging.info('copy destination %s', dest)
    record = receipt(dest)
    pending = record.with_suffix('.pending')
    issue = f'Interrupted copy. Preserve {dest} and inspect {pending}'
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(issue)
    saved = pending.read_bytes() if pending.exists() else None
    resume = saved is not None and saved != os.fsencode(dest)
    if resume:
        state = read_install_state(saved, args, info, dest, pending)
        logging.info('resuming %s from %s', dest, state['phase'])
    else:
        new_destination(target)
        record.parent.mkdir(mode=0o700, exist_ok=True)
        state = dict(operation=args.action, destination=str(dest), source=str(ROOT),
                     release=info['release'], arch=info['arch'], requested=args.release,
                     startup=None if args.action == 'copy' else startup_snapshot(info, dest),
                     files={}, backup=None)

    def checkpoint(phase, **extra):
        nonlocal saved
        state.update(phase=phase, **extra)
        data = json.dumps(state).encode()
        replace(pending, saved, data)
        saved = data
        logging.info('installation phase %s', phase)

    def check_startup(final=False):
        if args.action == 'copy':
            return
        path = startup(info)
        sign = fingerprint(path.read_bytes() if path.exists() else None)
        settings = state.get('startup')
        if not isinstance(settings, dict) or settings.get('path') != str(path):
            raise ValueError(issue)
        phase = state.get('phase')
        if final or phase in ('registered', 'verified'):
            allowed = (settings['after'],)
        elif phase == 'registering':
            allowed = (settings['before'], settings['after'])
        else:
            allowed = (settings['before'],)
        if sign not in allowed:
            raise ValueError('Startup changed. Automatic registration stopped. '+issue)
        if sign == settings['before'] and startup_snapshot(info, dest) != settings:
            raise ValueError('Inconsistent startup snapshot. '+issue)
        return sign == settings['after']

    check_startup()
    if not state['files']:
        if dest.exists() or record.exists() or state.get('phase') not in (None, 'building', 'copying'):
            # No trusted inventory: never adopt or delete an unknown tree.
            raise ValueError(issue)
        if args.action == 'setup' and state.get('phase') != 'copying':
            checkpoint('building')
            worker(args, 'build')
        checkpoint('copying')
        worker(args, 'copy')
        args.phase = 'copy receipt'
        files = inventory(dest)
        if not files or dest.is_symlink() or dest.resolve() != dest:
            raise ValueError(issue)
        checkpoint('copied', files=files)
    if not dest.is_dir() or inventory(dest) != state['files']:
        raise ValueError('Copy changed. '+issue)
    expected = json.dumps(state['files']).encode()
    if not record.exists() and state['phase'] == 'copied':
        replace(record, None, expected)
    if not record.exists() or record.read_bytes() != expected:
        raise ValueError(issue)
    if state['phase'] == 'copied':
        checkpoint('receipt')
    already_registered = check_startup()
    try:
        if args.action == 'copy':
            worker(args, 'start', dest)
        elif already_registered:
            # Never rewrite a completed registration on retry.
            if state['phase'] not in ('registered', 'verified'):
                checkpoint('registered')
            worker(args, 'verify', dest)
        else:
            configure(args, info, dest, checkpoint, state['startup'])
    except BaseException:
        # A resumed run must preserve everything found before this invocation.
        if not resume and args.action != 'copy':
            path = startup(info)
            current = path.read_bytes() if path.exists() else None
            if (fingerprint(current) == state['startup']['before']
                    and str(dest).replace("'", "''").encode() not in (current or b'')):
                remove_copy(dest, replacing=saved)
        raise
    check_startup(final=True)
    if checked_copy(dest)[1] != state['files']:
        raise ValueError(issue)
    checkpoint('verified')
    if pending.read_bytes() != saved:
        raise ValueError(issue)
    pending.unlink()


def inventory(dest):
    files = {}
    for folder, dirs, names in os.walk(dest, onerror=raise_error):
        for name in dirs+names:
            path = Path(folder)/name
            if path.is_symlink():
                value = 'link:'+os.readlink(path)
            elif path.is_dir():
                if path.resolve() != path:
                    raise ValueError('Unexpected directory link.')
                value = 'dir'
            elif path.is_file():
                value = hashlib.sha256(path.read_bytes()).hexdigest()
            else:
                raise ValueError('Unexpected file type.')
            files[str(path.relative_to(dest))] = value
    return files


def raise_error(error):
    raise error


def receipt(dest):
    key = hashlib.sha256(os.fsencode(dest)).hexdigest()
    return Path.home()/'.libis'/('copy-'+key+'.json')


def checked_copy(dest):
    if (not dest.is_dir() or dest.is_symlink() or dest != dest.resolve()
            or dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest)):
        raise ValueError('Expected the original copy directory.')
    record = receipt(dest)
    expected = json.loads(record.read_text(encoding='utf-8'))
    actual = inventory(dest)
    if not actual or actual != expected:
        raise ValueError('Copy has changed. No files removed.')
    return record, actual


def recover_removal(dest, record, pending, inspect_only=False):
    """Restore complete trees. Never merge, purge or replace partial trees."""
    issue = 'Inspect interrupted removal: '+str(pending)
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(issue)
    try:
        state = json.loads(pending.read_bytes())
        folder = Path(state['work'])
        expected = state['original']
        phase = state['phase']
        if (state['operation'] != 'uninstall' or state['destination'] != str(dest)
                or phase not in ('prepared', 'saved', 'deleting', 'deleted')
                or not expected or not isinstance(expected, dict)
                or folder.parent != dest.parent or not folder.name.startswith('.libis-remove-')
                or folder.resolve() != folder or folder == dest or folder.is_symlink()
                or (record.exists() and json.loads(record.read_bytes()) != expected)):
            raise ValueError(issue)
    except (ValueError, KeyError, TypeError, OSError) as error:
        raise ValueError(issue) from error
    staged = folder/'runtime'
    if any(p.is_symlink() or (p.exists() and (not p.is_dir() or p.resolve() != p))
           for p in (dest, staged)):
        raise ValueError(issue)
    if dest.exists():
        if staged.exists() or not record.exists() or inventory(dest) != expected:
            raise ValueError(issue)
        outcome = 'unchanged'
    elif staged.exists():
        if not record.exists() or inventory(staged) != expected:
            raise ValueError(f'Partial removal. Preserve remaining files at {staged} and {pending}')
        outcome = 'restore previous'
        if not inspect_only:
            staged.rename(dest)
    elif phase == 'deleted' or (phase == 'deleting' and folder.is_dir() and record.exists()):
        if folder.exists() and any(folder.iterdir()):
            raise ValueError(issue)
        outcome = 'completed'
        if not inspect_only:
            record.unlink(missing_ok=True)
    else:
        raise ValueError(issue)
    if not inspect_only:
        if folder.is_dir() and not any(folder.iterdir()):
            folder.rmdir()
        pending.unlink()
    logging.info('removal recovery %s inspect_only=%s directory=%s', outcome, inspect_only, folder)
    print('Interrupted removal:', outcome, folder)
    return outcome


def remove_copy(dest, default=False, replacing=None):
    record, expected = checked_copy(dest)
    if replacing is None and record.with_suffix('.pending').exists():
        raise ValueError('Inspect interrupted operation before removal: '+str(record))
    # A sibling ensures a same-volume rename before any deletion.
    recovery = Path(tempfile.mkdtemp(prefix='.libis-remove-', dir=dest.parent))
    logging.info('removal directory %s', recovery)
    staged = recovery/'runtime'
    pending = record.with_suffix('.pending')
    state = dict(operation='uninstall', default=default, source=str(ROOT),
                 destination=str(dest), work=str(recovery), original=expected)
    saved = replacing

    def checkpoint(phase):
        nonlocal saved
        state['phase'] = phase
        data = json.dumps(state).encode()
        replace(pending, saved, data)
        saved = data
        logging.info('removal phase %s', phase)

    checkpoint('prepared')
    try:
        dest.rename(staged)
        checkpoint('saved')
        if inventory(staged) != expected:
            raise ValueError('Changed while moving the copy.')
        checkpoint('deleting')
        for name in sorted(expected, key=lambda s: len(Path(s).parts), reverse=True):
            path = staged/name
            if expected[name] == 'dir':
                path.rmdir()
            else:
                path.unlink()
        staged.rmdir()
        checkpoint('deleted')
        record.unlink()
        recovery.rmdir()
        pending.unlink()
    except BaseException:
        print('Removal stopped. Inspect remaining files and restore from backup:',
              recovery, record, pending, file=sys.stderr)
        raise


def startup_code(text, keep_strings=True):
    """Ignore MATLAB comments but retain quoted paths and ambiguous expressions."""
    block = False
    for line in text.splitlines():
        if line.strip() == '%{':
            if block:
                raise ValueError('Review nested startup comments manually.')
            block = True
        elif line.strip() == '%}':
            if not block:
                raise ValueError('Review unmatched startup comment.')
            block = False
        elif not block:
            # Only suppress literal display arguments, never nested calls.
            code = ''
            stack = []
            i = 0
            while i < len(line):
                c = line[i]
                if c == '%':
                    break
                if c in '([{':
                    name = re.search(r'(?<![\w.])(disp|fprintf|warning)\s*$', code)
                    stack.append(bool(c == '(' and name))
                elif c in ')]}' and stack:
                    stack.pop()
                if c not in ("'", '"'):
                    code += c
                    i += 1
                    continue
                # A quote immediately after an operand is a transpose, including .'
                if c == "'" and re.search(r"[\w)\]}']\.?$", code):
                    code += c
                    i += 1
                    continue
                literal = re.match(r"'(?:''|[^'])*'" if c == "'" else r'"(?:""|[^"])*"', line[i:])
                if not literal:
                    # Ambiguous input must not conceal a real reference.
                    code += line[i:]
                    break
                piece = literal[0]
                display = stack and stack[-1] and code.rstrip().endswith(('(', ','))
                if not display and not keep_strings and re.search(r'\blibis_setup\b', piece):
                    raise ValueError('Review indirect startup reference manually.')
                code += piece if keep_strings and not display else ' '
                i += len(piece)
            yield code
    if block:
        raise ValueError('Review unclosed startup comment.')


def references_setup(text):
    code = '\n'.join(startup_code(text, keep_strings=False))
    return bool(re.search(r'\blibis_setup\b', code))


def check_references(info, dest):
    if info['active'] or info['setup'] or info['gateway']:
        raise ValueError('Disable startup and remove libis from the path first.')
    hits = info['startups'] or []
    for name in ([hits] if isinstance(hits, str) else hits):
        path = Path(name)
        if path.suffix != '.m':
            raise ValueError('Inspect startup manually before removal.')
        text = path.read_text(encoding='utf-8-sig')
        code = '\n'.join(startup_code(text)).replace("''", "'")
        if (managed_block(text.splitlines()) or str(dest).casefold() in code.casefold()
                or references_setup(text)):
            raise ValueError('Remove startup references before uninstalling.')


def registered(info, dest):
    """Recognize only the managed startup block for this specific copy."""
    hits = info['startups'] or []
    for name in ([hits] if isinstance(hits, str) else hits):
        path = Path(name)
        if path.suffix != '.m':
            raise ValueError('Inspect startup before updating.')
        data = path.read_bytes()
        text = data.decode('utf-8-sig')
        if references_setup(edit(data, None).decode('utf-8-sig')):
            raise ValueError('Review manual startup before updating.')
        managed = managed_block(text.splitlines())
        if managed and managed[2].resolve() == dest/'matlab'/'bin':
            return True
    return False


def recover_update(dest, record, pending, inspect_only=False):
    """Reconcile a terminated update using both manifests, never timestamps."""
    issue = 'Inspect interrupted update before retrying: '+str(pending)
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(issue)
    try:
        state = json.loads(pending.read_bytes())
        work = Path(state['work'])
        before = state['original']
        after = state['candidate']
        current = json.loads(record.read_bytes())
        if (state.get('operation', 'update') != 'update' or state['destination'] != str(dest) or not before or not isinstance(before, dict)
                or work.parent != dest.parent or not work.name.startswith('.libis-update-')
                or not work.is_dir() or work.resolve() != work or work == dest
                or state['phase'] not in ('copy', 'prepared', 'saved', 'switched', 'verified')):
            raise ValueError(issue)
    except (KeyError, TypeError, ValueError, OSError) as error:
        raise ValueError(issue) from error
    old, new = work/'previous', work/'candidate'
    if any(p.is_symlink() or (p.exists() and (not p.is_dir() or p.resolve() != p))
           for p in (old, new, dest)):
        raise ValueError(issue)
    live = inventory(dest) if dest.exists() else None
    if not old.exists():
        if live != before or current != before:
            raise ValueError(issue)
        outcome = 'unchanged'
    elif inventory(old) != before:
        raise ValueError(issue)
    elif state['phase'] == 'verified' and after and current == live == after:
        outcome = 'completed'
    elif current == before and (live is None or (after and live == after and not new.exists())):
        outcome = 'restore previous'
        if not inspect_only:
            if live is not None:
                dest.rename(new)
            old.rename(dest)
    else:
        raise ValueError(issue)
    if not inspect_only:
        pending.unlink()
    logging.info('recovery %s inspect_only=%s directory=%s', outcome, inspect_only, work)
    print('Interrupted update:', outcome, work)
    return outcome


def existing_destination(dest):
    if dest.is_symlink() or not os.access(dest.parent, os.W_OK):
        raise ValueError('Use the original copy with a writable parent.')
    return dest.resolve()


def update(args, info):
    args.phase = 'update inventory'
    default = args.dest is None
    args.dest = dest = existing_destination(args.dest or personal(info)/'libis')
    record = receipt(dest)
    pending = record.with_suffix('.pending')
    if pending.exists() or pending.is_symlink():
        outcome = recover_update(dest, record, pending)
        if outcome == 'completed':
            return
        raise ValueError('Previous copy preserved. Review recovery files and rerun update.')
    record, original = checked_copy(dest)
    registered_before = registered(info, dest)
    worker(args, 'build')
    work = Path(tempfile.mkdtemp(prefix='.libis-update-', dir=dest.parent))
    old, new = work/'previous', work/'candidate'
    logging.info('update destination %s recovery %s', dest, work)
    print('Update recovery directory:', work)
    previous = record.read_bytes()
    state = dict(operation='update', default=default, source=str(ROOT),
                 destination=str(dest), work=str(work), original=original, candidate=None)
    saved = None

    def checkpoint(phase):
        nonlocal saved
        args.phase = 'update '+phase
        logging.info('update phase %s', phase)
        state['phase'] = phase
        data = json.dumps(state).encode()
        replace(pending, saved, data)
        saved = data

    checkpoint('copy')
    try:
        args.dest = new
        worker(args, 'copy')
        worker(args, 'start', new)
        state['candidate'] = inventory(new)
        if not state['candidate'] or checked_copy(dest)[1] != original or record.read_bytes() != previous:
            raise ValueError('Copy changed during update.')
        checkpoint('prepared')
        dest.rename(old)
        checkpoint('saved')
        new.rename(dest)
        checkpoint('switched')
        worker(args, 'verify' if registered_before else 'start', dest)
        if inventory(dest) != state['candidate']:
            raise ValueError('New copy changed during update.')
        checkpoint('verified')
        replace(record, previous, json.dumps(state['candidate']).encode())
    except BaseException:
        failed = args.phase
        args.phase = 'update recovery'
        logging.info('recovering after %s', failed)
        recover_update(dest, record, pending)
        args.phase = failed
        raise
    finally:
        args.dest = dest
    pending.unlink()
    print('Previous copy retained:', old)


def execute(args):
    if args.action == 'update':
        return update(args, worker(args, 'probe'))
    if args.action == 'build':
        worker(args, 'build')
        worker(args, 'start')
        return
    if args.action == 'start':
        if args.mode == 'gui':
            return  # The GUI sends its own activation result.
        return worker(args, 'start', args.dest or ROOT)
    if args.action == 'enable':
        root = args.dest or ROOT
        info = worker(args, 'start', root)
        configure(args, info, root)
        return
    if args.action in ('copy', 'install', 'setup'):
        info = worker(args, 'probe')
        if args.action != 'copy':
            path = startup(info)
            edit(path.read_bytes() if path.exists() else b'', args.dest or ROOT)
        copy_runtime(args, info)
        return
    if args.action == 'disable':
        return configure(args, worker(args, 'probe'), None)
    if args.action == 'status':
        info = worker(args, 'status')
        print(json.dumps(info, ensure_ascii=False, indent=2))
        return
    if args.action == 'uninstall':
        info = worker(args, 'status')
        dest = existing_destination(args.dest or personal(info)/'libis')
        check_references(info, dest)
        args.phase = 'remove copy'
        remove_copy(dest, default=args.dest is None)
        return
    raise ValueError('Unsupported action')


@contextmanager
def exclusive(path):
    # OS releases the lock on exit, including crashes. Never unlink a live lock.
    with path.open('a+b') as stream:
        stream.seek(0)
        try:
            if os.name == 'nt':
                import msvcrt
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise ValueError('Check for another libis operation or lock permissions: '+str(path)) from exc
        yield


def preflight(args):
    info = worker(args, 'status' if args.action == 'status' else 'probe')
    if args.action in ('setup', 'install', 'enable', 'disable'):
        path = startup(info)
        edit(path.read_bytes() if path.exists() else b'',
             None if args.action == 'disable' else args.dest or ROOT)
    if args.action in ('copy', 'setup', 'install'):
        new_destination(args.dest or personal(info)/'libis')
    if args.action in ('uninstall', 'update'):
        dest = existing_destination(args.dest or personal(info)/'libis')
        record = receipt(dest)
        pending = record.with_suffix('.pending')
        if pending.exists() or pending.is_symlink():
            if args.action == 'update':
                recover_update(dest, record, pending, inspect_only=True)
            raise ValueError('Inspect pending operation: '+str(pending))
        checked_copy(dest)
        if args.action == 'uninstall':
            check_references(worker(args, 'status'), dest)
        else:
            registered(info, dest)
    if args.action in ('enable', 'start', 'copy', 'install'):
        worker(args, 'start', args.dest if args.dest and args.action in ('enable', 'start') else ROOT)
    if args.action in ('build', 'setup', 'update'):
        worker(args, 'check')
    print('Preflight OK:', args.profile, args.action, info['release'], info['arch'])


def offline_recovery(args):
    """Resolve a known journal under the user lock, without launching MATLAB."""
    if args.action not in ('update', 'uninstall'):
        return False
    if args.dest:
        dest = existing_destination(args.dest)
    else:
        matches = []
        for pending in (Path.home()/'.libis').glob('copy-*.pending'):
            if pending.is_symlink():
                raise ValueError('Inspect linked journal: '+str(pending))
            try:
                state = json.loads(pending.read_bytes())
            except (ValueError, UnicodeError):
                continue  # Earlier copy journals contain a plain destination.
            if not isinstance(state, dict) or state.get('operation') != args.action:
                continue
            if state.get('default') and state.get('source') == str(ROOT):
                matches.append(state.get('destination'))
        if not matches:
            return False
        if len(matches) != 1 or not isinstance(matches[0], str):
            raise ValueError('Select the interrupted operation with --dest.')
        dest = existing_destination(Path(matches[0]))
    if dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest):
        raise ValueError('Expected a separate runtime directory.')
    record = receipt(dest)
    pending = record.with_suffix('.pending')
    if not pending.exists() and not pending.is_symlink():
        return False
    args.phase = 'offline recovery'
    recover = recover_removal if args.action == 'uninstall' else recover_update
    result = recover(dest, record, pending, inspect_only=args.check)
    if args.check:
        raise ValueError('Recovery required. Rerun without --check: '+str(pending))
    if result != 'completed':
        raise ValueError('Previous copy preserved. Review recovery files before retrying.')
    return True


def check_inputs(args):
    args.phase = 'source verification'
    command = [sys.executable, '-B', str(ROOT/'cmake/distribution/master.py'),
               'verify', '--build-inputs']
    result = subprocess.run(command, cwd=ROOT, capture_output=True, encoding='utf-8',
                            errors='replace', env=dict(os.environ, PYTHONIOENCODING='utf-8'))
    if result.returncode:
        detail = result.stderr.strip() or result.stdout.strip()
        raise ValueError(
            'Input verification failed before launching MATLAB. Restore a complete source tree. '
            'Keep the installation record and retry the same command.\n'
            'MATLAB 起動前の入力検査で停止しました。ソース一式を復元し、'
            '中断記録を残したまま同じコマンドを再実行してください。\n' + detail)
    logging.info('source verification passed')


def main(argv):
    if argv == ['--from-matlab']:
        argv = json.loads(os.environ.pop('LIBIS_MATLAB_COMMAND', '[]'))
    args = parse(argv, defer_detection=True)
    if args.dry_run:
        print(args.profile, args.action, args.mode, args.dest or '(default)', args.release)
        return
    folder = Path.home()/'.libis'/'logs'
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=folder, suffix='.log', delete=False) as log:
        print('Log:', log.name, flush=True)
    logging.basicConfig(filename=log.name, format='%(asctime)s %(message)s', level=logging.INFO)
    if args.verbose:
        logging.getLogger().addHandler(logging.StreamHandler())
    started = time.monotonic()
    args.phase = 'environment'
    logging.info('%s %s %s', args.profile, args.action, args.mode)
    try:
        args.phase = 'lock'
        with ExitStack() as locks:
            locks.enter_context(exclusive(folder.parent/'setup.lock'))
            if offline_recovery(args):
                return
            if args.action in ('setup', 'build', 'update', 'copy', 'install'):
                # Apply the same gate to --check and to copying an existing build.
                check_inputs(args)
            args.phase = 'environment'
            if args.profile == 'auto':
                args.profile = detect()
            args.options = environment(args)
            logging.info('MATLAB=%s CMake=%s options=%s destination=%s', args.matlab,
                         shutil.which('cmake'), args.options, args.dest)
            if args.action in ('setup', 'build', 'update'):
                build = ROOT/'build'
                build.mkdir(exist_ok=True)
                locks.enter_context(exclusive(build/'.libis-setup.lock'))
            args.phase = 'preflight' if args.check else args.action
            if args.check:
                return preflight(args)
            execute(args)
        logging.info('batch checks complete')
        if args.mode != 'batch':
            op = {'start': 'start', 'build': 'start', 'copy': 'start', 'update': 'start',
                  'enable': 'verify', 'install': 'verify', 'setup': 'verify'}.get(args.action, 'status')
            worker(args, op, ROOT if args.action == 'uninstall' else args.dest or ROOT,
                   interactive=True)
    except BaseException as error:
        logging.error('failed during %s: %s', args.phase, error)
        print(f'{args.action} / {args.phase}: inspect {log.name} and check paths before retrying.',
              file=sys.stderr)
        raise
    finally:
        logging.info('total %.3fs', time.monotonic()-started)


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit('libis: '+str(exc))

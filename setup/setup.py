# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Source-tree MATLAB launcher. All workers run outside the checkout."""
import argparse
from contextlib import contextmanager, ExitStack
import errno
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
import unicodedata

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LIBIS_VERSION = '1.1.0'


COMMANDS = json.loads((HERE/'commands.json').read_text(encoding='utf-8'))
OPTION_ACTIONS = {name: COMMANDS[group] for name, group in COMMANDS['optionGroups'].items()}
OPTION_ACTIONS.update(COMMANDS['terminalOnly'])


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


def help_lines(ja=False, full=False, matlab=False, profile=None):
    """Render the shared command catalogue for one frontend."""
    h = COMMANDS['help']
    lang = int(ja)

    def row(label, description):
        text = description[lang]
        if matlab:
            label, text = label.replace('--', ''), text.replace('--', '')
        return f'  {label:22}{text}'

    if matlab:
        yield "libis('action', ...)    " + ("[ ] は省略可能" if ja else "Brackets indicate optional arguments.")
        yield ''
        yield h['session'][lang]
        yield row('start [version|path]', h['start'])
        yield row('start verbose', h['verboseStart'])
        for key in ('status', 'stop'):
            yield row(key, h[key])
        yield row('stop verbose', h['verboseStop'])
        yield ''
        yield h['management'][lang]
    else:
        yield h['shell'][lang]
        yield row('help [en|ja] [full]', ['Show examples. Add full for all options.',
                                           '使用例を表示。full で全オプションを表示'])
        yield row('start', h['launch'])
    for key in ('setup', 'update', 'build', 'copy', 'select', 'purge', 'uninstall'):
        label = key
        for alias, canonical in COMMANDS['aliases'].items():
            if canonical == key:
                label += ' | '+alias
        if key in COMMANDS['confirm']:
            if matlab:
                label += ' [folder]'
            else:
                label += ' PATH' if key == 'select' else ' --console'
        yield row(label, h[key])
    yield row('status --fresh' if matlab else 'status [--fresh]', h['fresh'])
    yield ''
    for note in h['notes' if matlab else 'shellNotes']:
        yield note[lang].replace('--', '') if matlab else note[lang]
    if full:
        yield ''
        yield 'オプション' if ja else 'Options'
        options = h['options']
        if not matlab:
            options = [entry for entry in options if entry[0] not in ('--dest PATH', '--batch')]
        for label, *description in options + h['matlab' if matlab else 'cli']:
            yield row(label, description)
    yield ''
    yield '使用例' if ja else 'Examples'
    if matlab:
        for example, *description in h['examples']:
            yield '  ' + example
            yield '    ' + description[lang]
    else:
        launcher = 'python3 setup/setup.py'
        if profile and profile != 'auto':
            ext = 'ps1' if profile == 'windows-msvc' else 'sh'
            launcher = f'./setup/{profile}.{ext}'
        examples = [
            ('setup --batch --check', 'Check prerequisites without installing.',
             '導入前に必要な環境を確認します。'),
            ('setup --batch', 'Install and select a copy under MATLAB userpath.',
             'MATLAB の userpath 以下に導入して選択します。'),
            ('status --summary', 'Show paths in a fresh MATLAB session.',
             '新しい MATLAB セッションでパスを確認します。'),
            ('start --selected --console', 'Start MATLAB with the selected copy in the terminal.',
             '選択中のコピーで端末から MATLAB を起動します。'),
            ('help ja full', 'Show all options in Japanese.', '日本語で全オプションを表示します。'),
        ]
        if profile in ('macos', 'macos-brew'):
            examples[2:2] = [
                ('setup --batch --parent ~/MATLAB-Drive/libis --check',
                 'Preview a versioned installation under an existing MATLAB Drive folder.',
                 'MATLAB Drive の既存フォルダに導入できるか確認します。'),
                ('select ~/MATLAB-Drive/libis --check',
                 'Test loading the Drive copy without switching.',
                 '選択を変えずに Drive 版の読み込みを試験します。'),
                ('select ~/MATLAB-Drive/libis',
                 'Type select to switch to Drive. Press Enter to cancel.',
                 'select と入力して Drive 版に切り替えます。Enter で取消。'),
                ('select ~/Documents/MATLAB/libis',
                 'Select the local copy for the next start.',
                 '次回の起動に使うローカル版を選択します。'),
                ('purge --check --dest ~/libis-local',
                 'Preview removal of an unselected runtime. No files are deleted.',
                 '未選択の実行用コピーを削除前に検査します。削除はしません。'),
            ]
        yield '  必要な行だけを実行してください。' if ja else '  Run only the commands you need.'
        for command, en_text, ja_text in examples:
            yield f'  {launcher} {command}'
            yield '    ' + (ja_text if ja else en_text)


def profiles():
    return ['auto'] + sorted(p.stem for p in (HERE/'profiles').glob('*.json') if p.is_file())


def show_help(argv):
    index = next(i for i, x in enumerate(argv) if x in ('-h', '--help'))
    prefix, options = argv[:index], argv[index+1:]
    if prefix and prefix[0] in profiles():
        prefix = prefix[1:]
    if (len(prefix) > 1 or (prefix and prefix[0] not in COMMANDS['actions'])
            or set(options) - set(COMMANDS['helpOptions']) or len(options) != len(set(options))
            or {'en', 'ja'} <= set(options)):
        raise ValueError('Use [action] --help [en|ja] [full].')
    profile = argv[0] if argv[0] in profiles() else None
    print(*help_lines('ja' in options, 'full' in options, profile=profile), sep='\n')


def parse(argv, *, defer_detection=False):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('profile', nargs='?', default='auto', choices=profiles())
    parser.add_argument('action', choices=COMMANDS['actions'])
    modes = parser.add_mutually_exclusive_group()
    for mode in COMMANDS['modes']:
        modes.add_argument('--'+mode, dest='mode', action='store_const', const=mode)
    parser.set_defaults(mode='batch')
    location = parser.add_mutually_exclusive_group()
    for switch in COMMANDS['switches']:
        parser.add_argument('--'+switch, action='store_true')
    for switch in COMMANDS['terminalOnly']:
        group = location if switch == 'selected' else parser
        group.add_argument('--'+switch, action='store_true')
    for name in COMMANDS['values']:
        if name in ('dest', 'parent'):
            location.add_argument('--'+name, type=Path)
        else:
            default = os.getenv('MATLAB_APP', 'matlab') if name == 'matlab' else os.getenv('LIBIS_MATLAB_STABLE', '')
            parser.add_argument('--'+name, default=default)
    plans = parser.add_mutually_exclusive_group()
    for plan in COMMANDS['plans']:
        plans.add_argument('--'+plan, action='store_true')
    # Normalize only a path immediately after select. Reuse --dest validation.
    pos = 1 if argv and argv[0] in profiles() else 0
    if (len(argv) > pos + 1 and argv[pos] == 'select'
            and not argv[pos + 1].startswith('-')):
        argv = [*argv[:pos + 1], '--dest', *argv[pos + 1:]]
        if not any('--' + mode in argv for mode in COMMANDS['modes']):
            argv.append('--console')
    args = parser.parse_args(argv)
    flags = [arg.split('=', 1)[0] for arg in argv if arg.startswith('--')]
    if len(flags) != len(set(flags)):
        parser.error('Duplicate option.')
    for name, actions in OPTION_ACTIONS.items():
        if getattr(args, name) and args.action not in actions:
            parser.error(f'--{name} requires ' + ' or '.join(actions) + '.')
    args.explicit_release = '--release' in flags
    for switch, rule in COMMANDS['terminalRules'].items():
        if not getattr(args, switch):
            continue
        for other in rule['exclude']:
            if getattr(args, other):
                parser.error(f'--{switch} excludes --{other}.')
        required = rule['require'].get(args.action)
        if required and not getattr(args, required):
            parser.error(f'{args.action} --{switch} requires --{required}.')
    placement = args.action in COMMANDS['placement']
    args.prompt_destination = (placement and not args.dest and not args.parent
                               and not args.check and not args.dry_run and '--batch' not in argv)
    if args.parent:
        args.parent = args.parent.expanduser()
        # Only dry-run uses this snapshot. Revalidate before real placement.
        args.preview_destination = versioned_destination(args.parent)
    if args.dest and placement:
        check_version_folder(args.dest)
    if args.profile == 'auto' and args.action not in COMMANDS['confirm'] and (args.dry_run or (not defer_detection and args.action not in ('update', 'uninstall'))):
        args.profile = detect()
    if args.dest and (any(c in str(args.dest) for c in ('\r', '\n', os.pathsep))
                      or not args.dest.is_absolute()):
        parser.error('Use an absolute destination with a supported action.')
    if (args.explicit_release or args.release) and not re.fullmatch(r'R20[0-9]{2}[ab]', args.release):
        parser.error('Expected --release in the form R2026b.')
    if not args.dry_run and args.dest and args.action == 'start':
        args.dest = args.dest.resolve(strict=True)
    return args


def environment(args):
    spec = (dict(host=platform.system()) if args.profile == 'auto' else
            json.loads((HERE/'profiles'/(args.profile+'.json')).read_text()))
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
    if args.action not in COMMANDS['build']:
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
    return response


def print_status(info, summary, *, desktop=False):
    if not isinstance(info, dict) or not isinstance(info.get('active'), bool):
        raise ValueError('Missing MATLAB activation state.')
    if summary:
        if not isinstance(info.get('summary'), str) or not info['summary'].strip():
            raise ValueError('Missing MATLAB status summary.')
        if not desktop:
            print(info['summary'].rstrip(), flush=True)
    else:
        print(json.dumps(info, ensure_ascii=False, indent=2), flush=True)


def check_release(args, info):
    if args.release and args.release != 'R' + str(info.get('release', '')):
        raise ValueError('Requested MATLAB release does not match the executable.')


def worker(args, operation, root=ROOT, interactive=False):
    previous = getattr(args, 'phase', 'operation')
    args.phase = operation
    started = time.monotonic()
    try:
        result = launch(args, operation, root, interactive)
        if operation == 'probe':
            check_release(args, result)
        if operation in ('probe', 'check', 'build') and args.action in COMMANDS['build'] and not args.release:
            # Pin the actual executable's release for the journal and subsequent workers.
            release = 'R' + str(result.get('release', ''))
            if not re.fullmatch(r'R20[0-9]{2}[ab]', release):
                raise ValueError('Cannot detect MATLAB release. Check --matlab or specify --release.')
            args.release = release
            logging.info('Detected MATLAB %s', release)
            print('Detected MATLAB', release, flush=True)
    except BaseException:
        logging.error('failed %s after %.3fs', operation, time.monotonic()-started)
        raise
    logging.info('finished %s in %.3fs', operation, time.monotonic()-started)
    args.phase = previous
    return result


def matlab_path(path):
    # macOS MATLAB returns decomposed filenames from which().
    return unicodedata.normalize('NFD', str(path)) if sys.platform == 'darwin' else str(path)


@contextmanager
def worker_directory():
    # Windows can retain the worker's current directory briefly after -wait.
    folder = tempfile.TemporaryDirectory()
    try:
        yield folder.name
    finally:
        for attempt in range(61):
            try:
                folder.cleanup()
                break
            except OSError as error:
                if getattr(error, 'winerror', None) != 32 or attempt == 60:
                    raise
                if not attempt:
                    logging.info('Waiting for MATLAB to release its working directory')
                time.sleep(0.2)


def launch(args, operation, root, interactive):
    logging.info('worker %s interactive=%s', operation, interactive)
    env = os.environ.copy()
    dll = dll_directory(args)
    if dll and operation in ('build', 'copy', 'start', 'check'):
        env['PATH'] = str(dll) + os.pathsep + env.get('PATH', '')
    env['LIBIS_SKIP_STARTUP'] = '1' if operation in ('build', 'check', 'start', 'copy', 'probe') else '0'
    env['LIBIS_WORKER'] = str(HERE)
    env.pop('LIBIS_MATLAB_COMMAND', None)
    # Keep the base workspace free of temporary variables in interactive sessions.
    command = ("if any(strcmp(strsplit(path,pathsep),getenv('LIBIS_WORKER'))), "
               "libis_dispatch(false); else, addpath(getenv('LIBIS_WORKER')); "
               "libis_dispatch(true); end")
    flags = ['-wait'] if os.name == 'nt' else []
    with worker_directory() as tmp:
        result = Path(tmp)/'result.json'
        request = dict(operation=operation, destination=str(args.dest or ''),
                       summary=args.summary, desktop=interactive and args.mode == 'gui',
                       interactive=interactive,
                       checkRelease=args.explicit_release or (args.action == 'start' and args.check),
                       root=matlab_path(root), options=args.options, release=args.release,
                       result=str(result))
        env['LIBIS_REQUEST'] = json.dumps(request, ensure_ascii=False)
        headless = '-noFigureWindows' if os.name == 'nt' else '-nodisplay'
        cmd = [args.matlab, *flags, '-sd', tmp, headless, '-batch', command]
        if interactive:
            cmd = [args.matlab, '-sd', str(root), '-r', command]
            if args.mode == 'console':
                cmd = [args.matlab, *flags, '-nodesktop', *cmd[1:]]
            process = subprocess.Popen(cmd, env=env, cwd=root)
            response = await_gui(process, result, mode=args.mode)
            if args.action == 'status' or args.summary:
                print_status(response, args.summary, desktop=args.mode == 'gui')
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


def dll_directory(args):
    """Use only the MSVC provider directory, never the entire build PATH."""
    if getattr(args, 'profile', None) != 'windows-msvc' or not os.getenv('VCPKG_ROOT'):
        return None
    folder = Path(os.environ['VCPKG_ROOT'])/'installed'/'x64-windows'/'bin'
    if (not folder.is_absolute() or any(c in str(folder) for c in ('\r', '\n', ';'))
            or not all((folder/name).is_file() for name in ('gmp-10.dll', 'mpfr-6.dll'))):
        return None
    return folder


VERSION_PATTERN = r'(?:0|[1-9][0-9]*)(?:[.](?:0|[1-9][0-9]*)){2}(?:-dev[.][1-9][0-9]*)?'


def numbered(root):
    return root.parent.name == 'libis' and len(root.name) <= 48 and bool(re.fullmatch(VERSION_PATTERN, root.name))


def launcher_payload(base, dll):
    # The launcher lives outside version trees. Retain earlier copies for rollback.
    config = json.dumps(dict(parent=str(base.parents[2]), dll=str(dll or '')),
                        ensure_ascii=False, sort_keys=True).encode()
    source = (ROOT/'libis.m').read_bytes()
    identity = hashlib.sha256(source + b'\\0' + config).hexdigest()
    return Path.home()/'.libis'/'launchers'/identity, source, config


def unified_startup(base, folder, *, legacy=False, copied=True):
    entry = str(folder).replace("'", "''")
    source = str(folder/'libis.m').replace("'", "''")
    anchor = str(base).replace("'", "''")
    prop = str(base.parents[2]/'prop.json').replace("'", "''")
    # MATLAB gives the startup directory priority over addpath. Only accept
    # the installed copy when it matches this registered launcher exactly.
    installed = str(base.parent.parent/'libis.m').replace("'", "''")
    allowed = f"strcmp(which('libis'),'{source}')"
    if not legacy and copied:
        allowed += (f" || (strcmp(which('libis'),'{installed}') && "
                    f"strcmp(fileread('{source}'),fileread('{installed}')))")
    guard = [] if legacy else [
        f"        if isfile('{prop}') && strcmp(jsonencode(getfield(jsondecode(fileread('{prop}')),'enable')),'true')"]
    return [
        f"% libis unified '{anchor}'",
        "if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1')",
        "    try",
        *guard,
        f"        addpath('{entry}','-begin');",
        f"        assert({allowed},'libis:shadow','Unexpected launcher.');",
        "        libis('start');",
        *([] if legacy else ["        end"]),
        "    catch libisStartupError",
        "        warning('libis:startup','%s',libisStartupError.message);",
        "        clear libisStartupError",
        "    end",
        "end"]


def previous_startup(base, dll):
    """Reconstruct an old startup block for recognition only."""
    parent = str(base.parents[2]).replace("'", "''")
    directory = str(base).replace("'", "''")
    provider = ''
    if dll:
        provider = "setenv('PATH',['" + str(dll).replace("'", "''") + "' pathsep libisPreviousStartupPath{2}]);"
    script = """% libis latest '@BASE@'
if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1') && isfolder('@ROOT@')
    if exist('libisStartupState','var') || exist('libisPreviousStartupPath','var')
        warning('libis:startup','libis: startup variable in use.');
    else
        libisPreviousStartupPath={path,getenv('PATH')};
        libisStartupState=struct();
        try
            libisStartupState.root='@ROOT@';
            libisStartupState.list=dir(libisStartupState.root);
            libisStartupState.list=libisStartupState.list([libisStartupState.list.isdir]);
            libisStartupState.names={libisStartupState.list.name};
            libisStartupState.names=libisStartupState.names(~cellfun('isempty',regexp(libisStartupState.names,'^@PATTERN@$','once')));
            libisStartupState.keys=zeros(numel(libisStartupState.names),4);
            libisStartupState.i=1;
            while libisStartupState.i<=numel(libisStartupState.names)
                libisStartupState.parts=sscanf(strrep(libisStartupState.names{libisStartupState.i},'-dev.','.'),'%d.%d.%d.%d');
                if numel(libisStartupState.parts)==3, libisStartupState.parts(4)=Inf; end
                libisStartupState.keys(libisStartupState.i,:)=libisStartupState.parts(:).';
                libisStartupState.i=libisStartupState.i+1;
            end
            [~,libisStartupState.order]=sortrows(libisStartupState.keys,[-1 -2 -3 -4]);
            libisStartupState.i=1;
            @DLL@
            while libisStartupState.i<=numel(libisStartupState.order)
                libisStartupState.name=libisStartupState.names{libisStartupState.order(libisStartupState.i)};
                libisStartupState.i=libisStartupState.i+1;
                libisStartupState.folder=fullfile(libisStartupState.root,libisStartupState.name);
                libisStartupState.bin=fullfile(libisStartupState.folder,'matlab','bin');
                libisStartupState.mex=fullfile(libisStartupState.folder,'build',['mex-R' version('-release') '-' mexext '-R2018a']);
                if ~isfile(fullfile(libisStartupState.bin,'libis_setup.m')) || ~isfile(fullfile(libisStartupState.mex,['multi_mex.' mexext])) || ~isfile(fullfile(libisStartupState.mex,'libis-build.json')) || ~isfile(fullfile(libisStartupState.folder,'matlab','runtime.sha256'))
                    continue
                end
                try
                    addpath(libisStartupState.bin);
                    assert(strcmp(which('libis_setup'),fullfile(libisStartupState.bin,'libis_setup.m')));
                    evalc('libis_setup(''local'',''R2018a'');');
                    disp(['libis ' libisStartupState.name ' を読み込みました。']);
                    break
                catch
                    path(libisPreviousStartupPath{1});
                    warning('libis:startup','libis %s could not be loaded.',libisStartupState.name);
                end
            end
        catch
            path(libisPreviousStartupPath{1});
            warning('libis:startup','libis: version selection failed.');
        end
        @RESET@
        clear libisStartupState libisPreviousStartupPath
    end
end"""
    values = dict(BASE=directory, ROOT=parent, PATTERN=VERSION_PATTERN, DLL=provider,
                  RESET="setenv('PATH',libisPreviousStartupPath{2});" if dll else '')
    script = re.sub(r'@([A-Z]+)@', lambda m: values[m[1]], script)
    return [line for line in script.splitlines() if line.strip()]


def startup_body(base, dll=None, *, fixed=False):
    """Generate a guarded automatic setup without changing manual diagnostics."""
    root = base.parent.parent
    if not fixed and numbered(root):
        return unified_startup(base, launcher_payload(base, dll)[0])
    directory = str(base).replace("'", "''")
    target = str(root).replace("'", "''")
    notice = ["            disp('libis を読み込みました。');"]
    if root == Path.home()/'Documents'/'MATLAB'/'libis':
        record = str(receipt(root)).replace("'", "''")
        notice = [
            "            if isfile('" + record + "') && ~isfile(fullfile('" + target + "','CMakeLists.txt'))",
            "                disp('libis を読み込みました。解除は libis(''uninstall'') を実行し、MATLAB 終了後に ~/Documents/MATLAB/libis を削除してください。');",
            "            else", "    " + notice[0], "            end"]
    save = "        libisPreviousStartupPath=path;"
    restore = "            path(libisPreviousStartupPath);"
    load_path, reset_path = [], []
    if dll is not None:
        provider = str(dll).replace("'", "''")
        save = "        libisPreviousStartupPath={path,getenv('PATH')};"
        restore = "            path(libisPreviousStartupPath{1});"
        load_path = ["            setenv('PATH',['" + provider + "' pathsep libisPreviousStartupPath{2}]);"]
        reset_path = ["            setenv('PATH',libisPreviousStartupPath{2});"]
    return [
        "if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1') && isfolder('" + target + "')",
        "    if ~isfile(fullfile('" + directory + "','libis_setup.m'))",
        "        warning('libis:missingSetup','libis: missing libis_setup.m');",
        "    elseif exist('libisPreviousStartupPath','var')",
        "        warning('libis:startup','libis: startup variable in use.');",
        "    else",
        save,
        "        try",
        "            addpath('" + directory + "');",
        "            assert(strcmp(which('libis_setup'),fullfile('" + directory + "','libis_setup.m')));",
        *load_path,
        "            evalc('libis_setup(''local'',''R2018a'');');",
        *reset_path,
        *notice,
        "        catch",
        *reset_path,
        restore,
        "            warning('libis:startup','libis: setup failed. Run libis(''start'') for details.');",
        "        end",
        "        clear libisPreviousStartupPath",
        "    end",
        "end"
    ]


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
    if len(marks) != 2 or marks[1]-marks[0] < 6:
        raise ValueError('Review existing manual or damaged libis block.')
    block = [line.strip() for line in lines[marks[0]:marks[1]+1]]
    paths = [line for line in block if line.startswith("addpath(")]
    match = re.fullmatch(r"addpath\('((?:[^']|'')+)'\);", paths[0]) if len(paths)==1 else None
    unified = block[2].startswith("% libis unified ")
    if unified:
        match = re.fullmatch(r"% libis unified '((?:[^']|'')+)'", block[2])
    if block[2].startswith("% libis latest "):
        match = re.fullmatch(r"% libis latest '((?:[^']|'')+)'", block[2])
    if (not match or block[1] not in ('% managed by libis automation',
            '% managed by libis automation new', '% managed by libis automation newline')):
        raise ValueError('Modified startup block. Review it manually.')
    base = Path(match[1].replace("''", "'"))
    if not base.is_absolute() or base.parts[-2:] != ('matlab', 'bin'):
        raise ValueError('Invalid startup directory.')
    if unified:
        parsed = re.fullmatch(r"addpath\('((?:[^']|'')+)','-begin'\);", paths[0]) if len(paths)==1 else None
        if parsed and numbered(base.parent.parent):
            folder = Path(parsed[1].replace("''", "'"))
            if (folder.parent == Path.home()/'.libis'/'launchers' and re.fullmatch('[a-f0-9]{64}',folder.name)
                    and any(block[2:-1] == [line.strip() for line in unified_startup(base, folder, legacy=old, copied=copy)]
                            for old, copy in ((False, True), (False, False), (True, False)))):
                return marks, block, base
        raise ValueError('Modified launcher block. Review it manually.')
    validate_legacy_block(block, base, paths)
    return marks, block, base


def validate_legacy_block(block, base, paths):
    """Recognize only unmodified pre-launcher startup blocks."""
    legacy = ["if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1')", paths[0],
              "libis_setup('local','R2018a');", 'end']
    dll = None
    for line in block:
        if line.startswith("setenv('PATH',['"):
            match = re.fullmatch(r"setenv\('PATH',\['((?:[^']|'')+)' pathsep libisPreviousStartupPath\{2\}\]\);", line)
            if not match:
                raise ValueError('Modified DLL directory in startup block.')
            dll = Path(match[1].replace("''", "'"))
            if not dll.is_absolute() or dll.parts[-3:] != ('installed', 'x64-windows', 'bin') or ';' in str(dll):
                raise ValueError('Invalid DLL directory in startup block.')
    if block[2:-1] not in (legacy, [line.strip() for line in previous_startup(base, dll)] if numbered(base.parent.parent) else [],
                           [line.strip() for line in startup_body(base, dll, fixed=True)]):
        raise ValueError('Modified startup block. Review it manually.')


def edit(data, root, created=False, dll=None):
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
                         *startup_body(Path(matlab_path(base)), dll), END, ''])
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


def new_destination(dest, *, archive=False):
    pending = recovery_paths(dest.resolve())[1]
    if pending.exists() and (dest.exists() or dest.is_symlink()):
        raise ValueError('Interrupted copy. Inspect '+str(pending))
    if (not dest.parent.is_dir() or not os.access(dest.parent, os.W_OK)
            or dest.exists() or dest.is_symlink() or dest.resolve().is_relative_to(ROOT)):
        raise ValueError('Use a new directory outside libis with an existing writable parent.')
    dest = dest.resolve()
    record, pending = recovery_paths(dest)
    if pending.is_symlink() or (pending.exists() and pending.read_bytes() != os.fsencode(dest)):
        raise ValueError('Interrupted copy. Inspect '+str(pending))
    if record.is_symlink() or (record.exists() and (pending.exists() or not record.is_file())):
        raise ValueError('Inspect existing installation receipt: '+str(record))
    if record.exists():
        # The user may have removed a runtime manually. Never reuse its inventory.
        data = recovery_object(record.read_bytes())
        markers = ('matlab/runtime.sha256','matlab/@multi/multi.m','matlab/bin/libis_setup.m')
        if not isinstance(data, dict) or not all(
                re.fullmatch('[0-9a-f]{64}', str(data.get(str(Path(n)), ''))) for n in markers):
            raise ValueError('Unrecognized installation receipt: '+str(record))
        if archive:
            if dest.exists() or dest.is_symlink() or pending.exists() or pending.is_symlink():
                raise ValueError('Destination changed before receipt recovery.')
            backup = Path(tempfile.mkdtemp(prefix='previous-receipt-', dir=record.parent))/record.name
            record.rename(backup)
            logging.info('Archived orphan receipt %s', backup)
            print('Previous installation receipt retained:', backup, flush=True)
        else:
            print('Setup will archive the previous installation receipt:', record)
    return dest


def fingerprint(data):
    return None if data is None else hashlib.sha256(data).hexdigest()


def require_unchanged(path, expected):
    # Keep this check adjacent to the mutation, even after a full inventory scan.
    if (path.is_symlink() or (path.exists() and not path.is_file())
            or (path.read_bytes() if path.exists() else None) != expected):
        raise ValueError('File changed. Preserve recovery files and inspect '+str(path))


def finish_journal(pending, data, record, expected):
    require_unchanged(record, expected)
    require_unchanged(pending, data)
    pending.unlink()


def recovery_object(data):
    """Read a receipt or journal without silently discarding duplicate fields."""
    def unique(pairs):
        obj = dict(pairs)
        if len(obj) != len(pairs):
            raise ValueError('Duplicate recovery field.')
        return obj

    try:
        state = json.loads(data, object_pairs_hook=unique)
    except RecursionError as error:
        raise ValueError('Excessive recovery record depth.') from error
    if not isinstance(state, dict):
        raise ValueError('Expected a recovery object.')
    return state


def read_install_state(saved, args, info, dest, pending):
    """Validate the whole journal before using any of its fields for recovery."""
    def require(valid):
        if not valid:
            raise ValueError('invalid field')

    def digest(value):
        return isinstance(value, str) and re.fullmatch('[0-9a-f]{64}', value)

    try:
        state = recovery_object(saved)
        require(set(state) == {
            'operation', 'source', 'destination', 'release', 'arch', 'requested',
            'phase', 'files', 'startup', 'backup'})
        require(state['operation'] in COMMANDS['placement'] and
                canonical_action(state['operation']) == args.action)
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
        require(settings is None and backup is None and phase not in ('registering', 'registered'))
        return state
    except (ValueError, TypeError, OSError, RecursionError, OverflowError) as error:
        raise ValueError(
            f'Interrupted copy: invalid or incompatible installation record {pending}. '
            f'Recovery stopped. Preserve {dest}, startup.m and the record. '
            'Check the original command, environment and backup before retrying. '
            '中断記録の破損または条件の不一致により復旧を停止しました。'
            'コピー、startup.m、中断記録を保管し、元の実行条件とバックアップを確認してください。'
        ) from error


def check_idle_gateways(dest, names):
    """macOS permits renaming a loaded MEX. Check only the affected bundles."""
    if sys.platform != 'darwin':
        return
    paths = [str(dest/name) for name in names
             if Path(name).name in ('multi_mex.mexmaca64', 'multi_mex.mexmaci64')
             and (dest/name).is_file() and not (dest/name).is_symlink()]
    if not paths:
        return
    result = subprocess.run(['/usr/sbin/lsof', '-nP', '-t', '--', *paths],
                            capture_output=True, timeout=30)
    if result.stdout.strip():
        raise ValueError('MEX in use. Stop libis and close other sessions before retrying.')
    if result.returncode != 1 or result.stderr.strip():
        raise ValueError('Could not determine whether the installed MEX is in use.')


def refresh_inventory(dest, overwrite):
    """Recognize local runtime copies, never a source tree or a sealed profile."""
    record, pending = recovery_paths(dest)
    if (dest.is_symlink() or not dest.is_dir() or dest.resolve() != dest
            or dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest)
            or any((dest/name).exists() for name in ('CMakeLists.txt', '.git', 'release.json', 'READY'))
            or record.is_symlink() or pending.exists()
            or pending.is_symlink()):
        raise ValueError('Expected an independent local runtime without a pending operation.')
    original = inventory(dest)
    for name in ('matlab/runtime.sha256','matlab/@multi/multi.m','matlab/bin/libis_setup.m'):
        if not re.fullmatch('[0-9a-f]{64}', original.get(str(Path(name)), '')):
            raise ValueError('Not a recognizable libis runtime copy.')
    if not overwrite and (dest/'matlab/runtime.sha256').read_bytes() != (ROOT/'matlab/runtime.sha256').read_bytes():
        raise ValueError('Different runtime version. Review the copy before using --overwrite.')
    return original


def mex_refresh_files(info, dest, candidate, original, files):
    """Replace the gateway even for bit-identical builds, retaining matching metadata."""
    bundle = Path('build')/('mex-R'+info['release']+'-'+info['extension']+'-R2018a')
    gateway = str(bundle/('multi_mex.'+info['extension']))
    local = str(bundle/'libis-local-build.json')
    if not {gateway, local, str(bundle/'libis-build.json')} <= files.keys():
        raise ValueError('Incomplete or mismatched MEX environment.')
    selected = {n:v for n,v in files.items()
                if (Path(n).is_relative_to(bundle) or n == 'build')
                and (n == gateway or original.get(n) != v)}
    if 'libis.m' in files and original.get('libis.m') != files['libis.m']:
        selected['libis.m'] = files['libis.m']
    if (local in selected and files[gateway] == original.get(gateway)
            and re.fullmatch('[0-9a-f]{64}', original.get(local, ''))):
        # The timestamp records a build event, not a change in binary identity.
        try:
            before = json.loads((dest/local).read_bytes())
            after = json.loads((candidate/local).read_bytes())
        except (ValueError, UnicodeError):
            return selected  # Repair a malformed old record with the verified new one.
        if isinstance(before, dict) and isinstance(after, dict) and 'createdUTC' in before and 'createdUTC' in after:
            del before['createdUTC'], after['createdUTC']
            if before == after:
                del selected[local]
    return selected


def refresh_settings(args, info, dest):
    values = {}
    paths = []
    if numbered(dest):
        paths.append(dest.parent/'prop.json')
    if args.action not in COMMANDS['placement']:
        paths.append(startup(info))
    for path in paths:
        if path.is_symlink():
            raise ValueError('Linked settings file: '+str(path))
        values[str(path)] = fingerprint(path.read_bytes() if path.exists() else None)
    return values


def validate_selection(state, info, issue):
    selected, original, expected = (state.get(k) for k in ('selected','original','candidate'))
    if (not isinstance(selected, list) or not selected or not all(isinstance(k, str) for k in selected)
            or selected != sorted(set(selected)) or not isinstance(original, dict)
            or not isinstance(expected, dict) or not set(selected) <= expected.keys()
            or {**original, **{k:expected[k] for k in selected}} != expected):
        raise ValueError(issue)
    bundle = Path('build')/('mex-R'+info['release']+'-'+info['extension']+'-R2018a')
    if not state['overwrite'] and str(bundle/('multi_mex.'+info['extension'])) not in selected:
        raise ValueError(issue)
    staging = state.get('staging')
    if not isinstance(staging, dict):
        raise ValueError(issue)
    for name in selected:
        path = Path(name)
        if (not path.parts or path.anchor or '..' in path.parts or str(path) != name
                or (not state['overwrite'] and name not in ('build', 'libis.m') and not path.is_relative_to(bundle))):
            raise ValueError(issue)
        if state.get('phase') == 'prepared' or expected[name] == 'dir':
            if staging.get(str(Path('candidate')/path)) != expected[name]:
                raise ValueError(issue)
        elif name in original and staging.get(str(Path('previous')/path)) != original[name]:
            raise ValueError(issue)


def recover_refresh(args, info, dest, saved, inspect_only=False):
    """Only recognize intact pre-move or fully verified post-move snapshots."""
    record, pending = recovery_paths(dest)
    state = recovery_object(saved)
    work = Path(state.get('work') or '.') if isinstance(state.get('work'), str) else None
    issue = f'Interrupted refresh. Preserve {dest}, {pending} and {work} for inspection.'
    if (state.get('format') != 2 or state.get('operation') != 'refresh'
            or state.get('destination') != str(dest) or state.get('source') != str(ROOT)
            or state.get('action') != args.action or state.get('overwrite') is not args.overwrite
            or state.get('release') != info['release'] or state.get('extension') != info['extension']
            or not work or work.parent != dest.parent or work == dest or work.resolve() != work
            or not work.name.startswith('.libis-refresh-') or not work.is_dir()
            or dest.is_symlink() or not dest.is_dir() or dest.resolve() != dest
            or record.is_symlink() or pending.is_symlink() or not pending.is_file()):
        raise ValueError(issue)
    validate_selection(state, info, issue)
    phase = state.get('phase')
    receipt_data = record.read_bytes() if record.exists() else None
    current = fingerprint(receipt_data)
    if phase == 'prepared':
        tree, settings, receipt_hash = 'original', 'settingsBefore', 'receiptBefore'
    elif phase == 'verified':
        tree, settings, receipt_hash = 'candidate', 'settingsAfter', 'receiptAfter'
    else:
        raise ValueError(issue)
    if (receipt_hash not in state or state[receipt_hash] != current
            or state.get(settings) != refresh_settings(args, info, dest)
            or state.get('staging') != inventory(work) or state.get(tree) != inventory(dest)
            or pending.read_bytes() != saved):
        raise ValueError(issue)
    if inspect_only:
        raise ValueError(f'Recovery required ({phase}): {pending}')
    finish_journal(pending, saved, record, receipt_data)
    print('Refresh recovery:', phase, work)
    return phase == 'verified'


def refresh_runtime(args, info, dest):
    """Stage and validate first. Replace only this MEX bundle unless explicitly requested."""
    original = refresh_inventory(dest, args.overwrite)
    record = receipt(dest)
    prior = record.read_bytes() if record.exists() else None
    bundle = Path('build')/('mex-R'+info['release']+'-'+info['extension']+'-R2018a')
    check_idle_gateways(dest, [bundle/('multi_mex.'+info['extension'])])
    managed = prior is not None and recovery_object(prior) == original
    if args.action == 'setup':
        worker(args, 'build')
    work = Path(tempfile.mkdtemp(prefix='.libis-refresh-', dir=dest.parent))
    candidate, old = work/'candidate', work/'previous'
    print('Refresh recovery directory:', work)
    try:
        args.dest = candidate
        worker(args, 'copy')
        worker(args, 'start', candidate)
    finally:
        args.dest = dest
    files = inventory(candidate)
    if not args.overwrite:
        files = mex_refresh_files(info, dest, candidate, original, files)
    count = sum(value != 'dir' for value in files.values())
    print('Refresh scope:', 'all supplied files' if args.overwrite else 'current MEX', count)
    for name, value in files.items():
        if name in original and (original[name] == 'dir') != (value == 'dir'):
            raise ValueError('File or directory conflict: '+name)
    if inventory(dest) != original or (record.read_bytes() if record.exists() else None) != prior:
        raise ValueError('Destination changed during staging.')
    check_idle_gateways(dest, files)
    # An unknown or extended manual copy must not become wholly uninstallable
    # just because this machine supplied a new binary.
    expected = {**original, **files}
    moved, created = [], []
    pending = record.with_suffix('.pending')
    record.parent.mkdir(mode=0o700, exist_ok=True)
    final_record = json.dumps(expected).encode() if managed and expected != original else prior
    state = dict(format=2, operation='refresh', source=str(ROOT), destination=str(dest),
                 action=args.action, overwrite=args.overwrite, release=info['release'],
                 extension=info['extension'], work=str(work), phase='prepared',
                 original=original, candidate=expected, selected=sorted(files),
                 staging=inventory(work), settingsBefore=refresh_settings(args, info, dest),
                 receiptBefore=fingerprint(prior), receiptAfter=fingerprint(final_record))
    journal = json.dumps(state).encode()
    replace(pending, None, journal)
    try:
        for name in sorted(files, key=lambda n: len(Path(n).parts)):
            target = dest/name
            if files[name] == 'dir':
                if name not in original:
                    target.mkdir()
                    created.append(target)
                continue
            backup = old/name
            if name in original:
                backup.parent.mkdir(parents=True, exist_ok=True)
                target.rename(backup)
            moved.append((target, backup))
            (candidate/name).rename(target)
        if inventory(dest) != expected:
            raise ValueError('Copy changed during refresh.')
        worker(args, 'start', dest)
        if refresh_settings(args, info, dest) != state['settingsBefore']:
            raise ValueError('Settings changed during refresh.')
        def finalize():
            nonlocal journal
            if inventory(dest) != expected:
                raise ValueError('Copy changed during verification.')
            require_unchanged(record, prior)
            state.update(phase='verified', staging=inventory(work),
                         settingsAfter=refresh_settings(args, info, dest))
            verified = json.dumps(state).encode()
            replace(pending, journal, verified)
            journal = verified
            if final_record != prior:
                replace(record, prior, final_record)

        finalize()
    except BaseException:
        # A concurrent edit must stay in place, even if the operation failed.
        issue = f'Preserve {work}, {pending} and {dest}. Inspect changes before retrying.'
        live, previous = inventory(dest), inventory(old)
        if refresh_settings(args, info, dest) != state['settingsBefore']:
            raise ValueError(issue)
        for target, backup in moved:
            name = str(target.relative_to(dest))
            staged = candidate/name
            if (previous.get(name) != original.get(name)
                    or (name in live and (live[name] != files[name] or staged.exists() or staged.is_symlink()))
                    or (name not in live and not (staged.exists() or staged.is_symlink()))):
                raise ValueError(issue)
        require_unchanged(record, prior)
        require_unchanged(pending, journal)
        for target, backup in reversed(moved):
            if target.exists() or target.is_symlink():
                target.rename(candidate/target.relative_to(dest))
            if backup.exists() or backup.is_symlink():
                backup.rename(target)
        for path in reversed(created):
            remove_empty_folder(path)
        if inventory(dest) != original or refresh_settings(args, info, dest) != state['settingsBefore']:
            raise ValueError(issue)
        finish_journal(pending, journal, record, prior)
        raise
    finish_journal(pending, journal, record, final_record)
    print('Previous files retained:', old)


class InstallationCancelled(ValueError):
    pass


def select_folder(initial):
    if sys.platform == 'darwin':
        # Homebrew Python may ship without Tk. Distinguish Cancel from no GUI.
        script = '''on run argv
try
    set dest to choose folder with prompt (item 2 of argv) default location (POSIX file (item 1 of argv))
    return POSIX path of dest
on error number -128
    return ""
end try
end run'''
        try:
            result = subprocess.run(['/usr/bin/osascript', '-e', script, str(initial),
                                     'コピー先の親フォルダを選択 (libis/'+LIBIS_VERSION+')'],
                                    capture_output=True, text=True, encoding='utf-8')
        except OSError as error:
            logging.warning('Cannot launch folder picker (%s). Falling back to console input.', error)
            return None
        if result.returncode == 0:
            return result.stdout.removesuffix('\n')
        logging.warning('Folder picker unavailable. Falling back to console input.')
        return None
    try:
        import tkinter as tk
        from tkinter import filedialog
    except ImportError:
        return None
    try:
        window = tk.Tk()
    except tk.TclError:
        return None
    try:
        window.withdraw()
        return filedialog.askdirectory(parent=window, initialdir=str(initial), mustexist=True,
                                       title=f'コピー先の親フォルダを選択 (libis/{LIBIS_VERSION})')
    finally:
        window.destroy()


def check_version_folder(folder):
    if (folder.parent.name == 'libis' and
            re.fullmatch(r'[0-9]+[.][0-9]+[.][0-9]+(-dev[.][0-9]+)?', folder.name)
            and folder.name != LIBIS_VERSION):
        raise ValueError('Choose libis or the matching version folder.')


def versioned_destination(parent):
    if (not parent.is_absolute() or not parent.is_dir()
            or any(c in str(parent) for c in ('\r', '\n', os.pathsep))
            or '..' in parent.parts or parent.is_symlink()):
        raise ValueError('Select an existing absolute directory.')
    check_version_folder(parent)
    if parent.parent.name == 'libis' and parent.name == LIBIS_VERSION:
        return parent
    container = parent if parent.name == 'libis' else parent/'libis'
    return container/LIBIS_VERSION


def choose_destination(args, info):
    if args.dest is not None:
        return args.dest
    initial = getattr(args, 'parent', None) or personal(info)
    parent = initial
    if getattr(args, 'prompt_destination', False):
        chosen = select_folder(initial) if args.mode == 'gui' else None
        if chosen is None:
            try:
                chosen = input(f'コピー先の親フォルダ (libis/{LIBIS_VERSION}) [{initial}] (q: cancel): ').strip() or str(initial)
            except EOFError:
                raise ValueError('No input. Specify --dest or --batch.') from None
        if not chosen or chosen.lower() == 'q':
            raise InstallationCancelled('Installation cancelled.')
        parent = Path(chosen).expanduser()
    target = versioned_destination(parent)
    print('Copy destination:', target, flush=True)
    return target


def prepare_parent(container, *, check=False):
    if (container.is_symlink() or container.resolve().is_relative_to(ROOT)
            or (container.exists() and not container.is_dir())):
        raise ValueError('Choose a separate libis directory outside the source tree.')
    if not container.exists():
        if not container.parent.is_dir() or not os.access(container.parent, os.W_OK):
            raise ValueError('Choose a writable parent directory.')
        if not check:
            container.mkdir()


def placement_journal(args, info, dest):
    """Classify pending placement without changing any file."""
    record, pending = recovery_paths(dest)
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(f'Interrupted copy. Preserve {dest} and inspect {pending}')
    if not pending.exists():
        return 'new', None, None
    saved = pending.read_bytes()
    if saved == os.fsencode(dest):
        return 'legacy', saved, None
    try:
        if recovery_object(saved).get('operation') == 'refresh':
            return 'refresh', saved, None
    except ValueError:
        pass  # Use the detailed installation diagnostic below.
    return 'install', saved, read_install_state(saved, args, info, dest, pending)


def copy_runtime(args, info):
    """Keep the journal through the final independent MATLAB check."""
    args.phase = 'copy destination'
    target = choose_destination(args, info)
    if args.dest is None:
        prepare_parent(target.parent)
    if target.is_symlink():
        raise ValueError('Use a real destination directory.')
    args.dest = dest = target.resolve()
    if dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest):
        raise ValueError('Choose a separate runtime directory.')
    logging.info('copy destination %s', dest)
    record, pending = recovery_paths(dest)
    issue = f'Interrupted copy. Preserve {dest} and inspect {pending}'
    kind, saved, state = placement_journal(args, info, dest)
    if kind == 'refresh':
        if recover_refresh(args, info, dest, saved):
            return
        return refresh_runtime(args, info, dest)
    if kind == 'new' and dest.is_dir():
        return refresh_runtime(args, info, dest)
    resume = kind == 'install'
    if resume:
        logging.info('resuming %s from %s', dest, state['phase'])
    else:
        new_destination(target, archive=True)
        record.parent.mkdir(mode=0o700, exist_ok=True)
        state = dict(operation=args.action, destination=str(dest), source=str(ROOT),
                     release=info['release'], arch=info['arch'], requested=args.release,
                     startup=None,
                     files={}, backup=None)

    def checkpoint(phase, **extra):
        nonlocal saved
        state.update(phase=phase, **extra)
        data = json.dumps(state).encode()
        replace(pending, saved, data)
        saved = data
        logging.info('installation phase %s', phase)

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
    worker(args, 'start', dest)
    receipt_data = record.read_bytes()
    if checked_copy(dest)[1] != state['files'] or recovery_object(receipt_data) != state['files']:
        raise ValueError(issue)
    checkpoint('verified')
    finish_journal(pending, saved, record, receipt_data)


DRIVE_TAG = '.MATLABDriveTag'


def drive_tag(path, entry):
    """Recognize only a single regular file containing a canonical UUIDv4."""
    return (stat.S_ISREG(entry.st_mode) and entry.st_nlink == 1 and entry.st_size == 36
            and re.fullmatch(rb'[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}',
                             path.read_bytes(), re.IGNORECASE) is not None)


def under_matlab_drive(dest):
    for parent in dest.parents:
        marker = parent/DRIVE_TAG
        try:
            if drive_tag(marker, marker.lstat()):
                return True
        except FileNotFoundError:
            continue
    return False


def retiring_marker(folder):
    """Only a verified Drive marker may remain in a retiring directory."""
    if folder.is_symlink() or folder.resolve() != folder:
        raise ValueError('Unexpected directory link.')
    marker = folder/DRIVE_TAG
    entries = list(folder.iterdir())
    if not entries:
        return None
    if entries == [marker] and under_matlab_drive(folder):
        try:
            if drive_tag(marker, marker.lstat()):
                return marker
        except FileNotFoundError:
            return None
    raise ValueError('Unexpected contents in retiring directory: '+str(folder))


def remove_empty_folder(folder):
    # Drive may recreate the marker after unlink. Never recurse into new entries.
    for attempt in range(3):
        try:
            folder.rmdir()
            return
        except OSError as exc:
            if attempt == 2 or exc.errno not in (errno.ENOTEMPTY, errno.EEXIST):
                raise
            marker = retiring_marker(folder)
            if marker is not None:
                marker.unlink(missing_ok=True)


def inventory(dest, stats=None):
    files = {}
    drive = None
    for folder, dirs, names in os.walk(dest, onerror=raise_error):
        for name in dirs+names:
            path = Path(folder)/name
            # Drive can add these between copying and the independent load check.
            # Never follow a marker link or exclude arbitrary dotfiles.
            if name == DRIVE_TAG:
                if drive is None:
                    drive = under_matlab_drive(dest)
                if drive:
                    try:
                        valid = drive_tag(path, path.lstat())
                    except FileNotFoundError:
                        continue
                    if not valid:
                        raise ValueError('Unexpected MATLAB Drive marker: '+str(path))
                    continue
            entry = path.lstat()
            if stat.S_ISLNK(entry.st_mode):
                value = 'link:'+os.readlink(path)
                if stats is not None:
                    stats['bytes'] += entry.st_size
            elif stat.S_ISDIR(entry.st_mode):
                if path.resolve() != path:
                    raise ValueError('Unexpected directory link.')
                value = 'dir'
            elif stat.S_ISREG(entry.st_mode):
                content = path.read_bytes()
                value = hashlib.sha256(content).hexdigest()
                if stats is not None:
                    stats['bytes'] += len(content)
                    if 'normalized' in stats and path.suffix == '.m' and b'\r\n' in content:
                        stats['normalized'][str(path.relative_to(dest))] = fingerprint(content.replace(b'\r\n',b'\n'))
            else:
                raise ValueError('Unexpected file type.')
            files[str(path.relative_to(dest))] = value
    return files


def raise_error(error):
    raise error


def receipt(dest):
    key = hashlib.sha256(os.fsencode(dest)).hexdigest()
    return Path.home()/'.libis'/('copy-'+key+'.json')


def recovery_paths(dest):
    record = receipt(dest)
    return record, record.with_suffix('.pending')


def checked_copy(dest, stats=None):
    if (not dest.is_dir() or dest.is_symlink() or dest != dest.resolve()
            or dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest)):
        raise ValueError('Expected the original copy directory.')
    record = receipt(dest)
    raw = record.read_bytes()
    expected = recovery_object(raw)
    if stats is not None:
        stats['receipt'] = raw
    actual = inventory(dest, stats) if stats is not None else inventory(dest)
    if not actual or actual != expected:
        raise ValueError('Copy has changed. No files removed.')
    return record, actual


def recover_removal(dest, record, pending, inspect_only=False, snapshot=None):
    """Restore complete trees. Never merge, purge or replace partial trees."""
    issue = 'Inspect interrupted removal: '+str(pending)
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(issue)
    try:
        data = pending.read_bytes()
        if snapshot is not None and data != snapshot:
            raise ValueError(issue)
        receipt_data = record.read_bytes() if record.exists() else None
        state = recovery_object(data)
        folder = Path(state['work'])
        expected = state['original']
        phase = state['phase']
        if (state['operation'] != 'uninstall' or state['destination'] != str(dest)
                or phase not in ('prepared', 'saved', 'deleting', 'deleted')
                or not expected or not isinstance(expected, dict)
                or folder.parent != dest.parent or not folder.name.startswith('.libis-remove-')
                or folder.resolve() != folder or folder == dest or folder.is_symlink()
                or (record.exists() and recovery_object(receipt_data) != expected)):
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
            require_unchanged(record, receipt_data)
            require_unchanged(pending, data)
            staged.rename(dest)
    elif phase == 'deleted' or (phase == 'deleting' and folder.is_dir() and record.exists()):
        if folder.exists():
            retiring_marker(folder)
        outcome = 'completed'
        if not inspect_only:
            require_unchanged(record, receipt_data)
            require_unchanged(pending, data)
            record.unlink(missing_ok=True)
            receipt_data = None
    else:
        raise ValueError(issue)
    if not inspect_only:
        if folder.is_dir():
            remove_empty_folder(folder)
        finish_journal(pending, data, record, receipt_data)
    logging.info('removal recovery %s inspect_only=%s directory=%s', outcome, inspect_only, folder)
    print('Interrupted removal:', outcome, folder)
    return outcome


def remove_copy(dest, default=False, replacing=None, *, verified=None, guard=None):
    # Only purge supplies a freshly checked inventory under the same setup lock.
    if verified is None:
        record, expected = checked_copy(dest)
        check_idle_gateways(dest, expected)
    else:
        record = receipt(dest)
        expected, receipt_data = verified
        purge_idle(dest, expected)
        guard()
        require_unchanged(record, receipt_data)
    pending = record.with_suffix('.pending')
    if replacing is None and (pending.exists() or pending.is_symlink()):
        raise ValueError('Inspect interrupted operation before removal: '+str(record))
    if verified is None:
        receipt_data = record.read_bytes()
        if recovery_object(receipt_data) != expected:
            raise ValueError('Receipt changed before removal.')
    # A sibling ensures a same-volume rename before any deletion.
    recovery = Path(tempfile.mkdtemp(prefix='.libis-remove-', dir=dest.parent))
    logging.info('removal directory %s', recovery)
    staged = recovery/'runtime'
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
        require_unchanged(record, receipt_data)
        require_unchanged(pending, saved)
        for name in sorted(expected, key=lambda s: len(Path(s).parts), reverse=True):
            path = staged/name
            if expected[name] == 'dir':
                remove_empty_folder(path)
            else:
                path.unlink()
        remove_empty_folder(staged)
        checkpoint('deleted')
        require_unchanged(record, receipt_data)
        require_unchanged(pending, saved)
        record.unlink()
        remove_empty_folder(recovery)
        finish_journal(pending, saved, record, None)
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
        if (managed and managed[1][2].startswith(('% libis latest ', '% libis unified ')) and numbered(dest)
                and managed[2].parents[2].resolve() == dest.parent.resolve()):
            return True
        if managed and matlab_path(managed[2].resolve()) == matlab_path(dest/'matlab'/'bin'):
            return True
    return False


def recover_update(dest, record, pending, inspect_only=False, snapshot=None):
    """Reconcile a terminated update using both manifests, never timestamps."""
    issue = 'Inspect interrupted update before retrying: '+str(pending)
    if pending.is_symlink() or record.is_symlink():
        raise ValueError(issue)
    try:
        data = pending.read_bytes()
        if snapshot is not None and data != snapshot:
            raise ValueError(issue)
        receipt_data = record.read_bytes() if record.exists() else None
        state = recovery_object(data)
        work = Path(state['work'])
        before = state['original']
        after = state['candidate']
        current = recovery_object(receipt_data)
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
            require_unchanged(record, receipt_data)
            require_unchanged(pending, data)
            if live is not None:
                dest.rename(new)
            require_unchanged(record, receipt_data)
            require_unchanged(pending, data)
            old.rename(dest)
    else:
        raise ValueError(issue)
    if not inspect_only:
        finish_journal(pending, data, record, receipt_data)
    logging.info('recovery %s inspect_only=%s directory=%s', outcome, inspect_only, work)
    print('Interrupted update:', outcome, work)
    return outcome


def existing_destination(dest):
    if dest.is_symlink() or not os.access(dest.parent, os.W_OK):
        raise ValueError('Use the original copy with a writable parent.')
    return dest.resolve()


def installed_destination(args, info):
    return existing_destination(args.dest or personal(info)/'libis'/LIBIS_VERSION)


def update(args, info):
    args.phase = 'update inventory'
    default = args.dest is None
    args.dest = dest = installed_destination(args, info)
    record, pending = recovery_paths(dest)
    if pending.exists() or pending.is_symlink():
        outcome = recover_update(dest, record, pending)
        if outcome == 'completed':
            return
        raise ValueError('Previous copy preserved. Review recovery files and rerun update.')
    record, original = checked_copy(dest)
    check_idle_gateways(dest, original)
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
        check_idle_gateways(dest, original)
        require_unchanged(record, previous)
        require_unchanged(pending, saved)
        dest.rename(old)
        checkpoint('saved')
        require_unchanged(record, previous)
        require_unchanged(pending, saved)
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
    finish_journal(pending, saved, record, json.dumps(state['candidate']).encode())
    print('Previous copy retained:', old)


def selection_record(launcher):
    folder = Path.home()/'.libis'
    if folder.is_symlink():
        raise ValueError('Unexpected link: '+str(folder))
    return folder/('selection-'+fingerprint(str(launcher).encode())+'.journal')


def recover_selection(files, *, inspect_only=False):
    launcher, config = files
    record = selection_record(launcher)
    if record.is_symlink():
        raise ValueError('Unexpected link: '+str(record))
    if not record.exists():
        return
    raw = record.read_bytes()
    state = json.loads(raw)
    old = None if state['backup'] is None else bytes.fromhex(state['backup'])
    pair = [fingerprint(v) for v in files.values()]
    if (state['path'] != str(launcher) or fingerprint(old) != state['before'][0]
            or state['phase'] != 'selecting'):
        raise ValueError('Invalid selection journal: '+str(record))
    for path, value in files.items():
        require_unchanged(path, value)
    partial = pair != state['after'] and pair != state['before']
    if partial and pair != [state['after'][0], state['before'][1]]:
        raise ValueError('Selection changed. Preserve and inspect '+str(record))
    if inspect_only:
        print('Pending selection:', 'restore launcher' if partial else 'clear journal', record)
        return
    if partial:
        if old is None:
            require_unchanged(launcher, files[launcher])
            launcher.unlink()
        else:
            replace(launcher, files[launcher], old)
        files[launcher] = old
    require_unchanged(record, raw)
    record.unlink()


def selection_files(info, *, recover=False):
    folder = personal(info)
    files = {}
    for name in ('libis.m', 'libis.json'):
        path = folder/name
        if (path.is_symlink() or not os.access(folder, os.W_OK)
                or path.exists() and (not path.is_file() or not os.access(path, os.W_OK))):
            raise ValueError('Cannot replace '+str(path))
        files[path] = path.read_bytes() if path.exists() else None
    if recover:
        recover_selection(files)
    return files


def select_copy(args, before):
    """Commit the pointer last, under setup.lock. Preserve concurrent edits."""
    launcher, config = before
    dest = args.dest
    tree = dest.parent if numbered(dest) else dest
    source = (ROOT/'libis.m').read_bytes()
    data = selection_data(tree, not numbered(dest), args)
    payload = json.dumps(data, ensure_ascii=False).encode()
    record = selection_record(launcher)
    record.parent.mkdir(mode=0o700, exist_ok=True)
    old = before[launcher]
    raw = json.dumps(dict(path=str(launcher), phase='selecting',
                          backup=None if old is None else old.hex(),
                          before=[fingerprint(v) for v in before.values()],
                          after=[fingerprint(source), fingerprint(payload)])).encode()
    for path, value in before.items():
        require_unchanged(path, value)
    replace(record, None, raw)
    try:
        replace(launcher, old, source)
        require_unchanged(launcher, source)
        replace(config, before[config], payload)
    except BaseException:
        recover_selection({p: p.read_bytes() if p.exists() else None for p in before})
        raise
    require_unchanged(record, raw)
    record.unlink()
    print("Selected", tree, "Run libis('start') in your code or startup.m.")


def selection_data(tree, fixed, args):
    return dict(root=matlab_path(tree), fixed=fixed, dll=str(dll_directory(args) or ''))


def managed_runtime(dest, stats=None):
    record, pending = recovery_paths(dest)
    if (record.is_symlink() or not record.is_file() or pending.exists() or pending.is_symlink()
            or any((dest/n).exists() for n in ('READY', 'release.json', 'CMakeLists.txt', '.git'))):
        raise ValueError('Expected a recorded local copy with no pending operation: '+str(dest))
    if stats is not None:
        stats.update(bytes=0)
    _, files = checked_copy(dest, stats)
    for name in ('libis.m', 'matlab/runtime.sha256', 'matlab/bin/libis_setup.m', 'matlab/@multi/multi.m'):
        if not re.fullmatch('[0-9a-f]{64}', files.get(str(Path(name)), '')):
            raise ValueError('Incomplete local runtime.')
    for name, value in files.items():
        if value.startswith('link:'):
            p = Path(name)
            if (len(p.parts) != 4 or p.parts[0] != 'build' or p.parent.name != 'libis-deps'
                    or p.name not in ('libgmp.10.dylib', 'libmpfr.6.dylib', 'libgmp.so.10', 'libmpfr.so.6')
                    or not (dest/p).is_file()):
                raise ValueError('Unexpected runtime link: '+name)
    return files


def ordered_copies(tree):
    if numbered(tree):
        raise ValueError('Select the libis parent of the numbered version.')
    if (tree/'matlab').is_dir():
        return [tree], True
    if tree.name != 'libis':
        raise ValueError('Choose a libis parent or a fixed runtime.')
    def key(p):
        parts = list(map(int, p.name.replace('-dev.', '.').split('.')))
        return (*parts[:3], len(parts) == 3, parts[-1])
    return sorted((p for p in tree.iterdir() if numbered(p) and p.is_dir()),
                  key=key, reverse=True), False


def runtime_manifest(raw, files, normalized):
    """Use the candidate's own LF-normalized release manifest, not the source tree."""
    listed = set()
    for line in raw.decode('ascii').splitlines():
        if not line:
            continue
        match = re.fullmatch(r'([0-9a-f]{64})  ([a-zA-Z0-9_@.-]+(?:/[a-zA-Z0-9_@.-]+)*)', line)
        if not match:
            raise ValueError('Malformed runtime checksum entry.')
        digest, name = match.groups()
        if name in listed or any(part in ('.', '..') for part in name.split('/')):
            raise ValueError('Duplicate or invalid runtime path: '+name)
        listed.add(name)
        key = str(Path(name))
        if normalized.get(key, files.get(key)) != digest:
            raise ValueError('Runtime checksum mismatch: '+name)
    required = {'matlab/@multi/multi.m', 'matlab/bin/libis_setup.m', 'matlab/bin/libis_verify.m'}
    samples = ('basic cancellation interval_basics linear_system machine_epsilon matrix_conversion '
               'plot_eigenvalues prescribed_spectrum sample_bidiag_lower sample_bidiag_upper sample_matTN')
    required.update('samples/matlab/'+name+'.m' for name in samples.split())
    required.update(Path(n).as_posix() for n in files if n.endswith('.m') and
                    Path(n).parent.as_posix() in ('matlab/@multi','matlab/bin','test/matlab','samples/matlab'))
    if required - listed:
        raise ValueError('Unlisted runtime files: '+', '.join(sorted(required-listed)))


def selection_providers(bundle, data, extension):
    if extension == 'mexw64':
        search = data['dll'] or os.environ.get('PATH','')
        pairs = []
        for prefix in ('', 'lib'):
            names = [prefix+n for n in ('gmp-10.dll','mpfr-6.dll')]
            found = [next((Path(d)/n for d in search.split(os.pathsep)
                           if Path(d).is_absolute() and (Path(d)/n).is_file()), None) for n in names]
            if all(found) and found[0].parent == found[1].parent:
                pairs.append(found)
        if len(pairs) != 1:
            raise ValueError('Cannot identify the DLL pair. Check PATH or the MSVC profile.')
        paths = pairs[0]
    else:
        names = (('libgmp.10.dylib','libmpfr.6.dylib') if extension.startswith('mexmac')
                 else ('libgmp.so.10','libmpfr.so.6'))
        paths = [bundle/'libis-deps'/name for name in names]
    result = {}
    for key, path in zip(('gmp','mpfr'), paths):
        target = path.resolve(strict=True)
        if not target.is_file():
            raise ValueError('Missing dependency: '+str(path))
        result[key] = (str(target), fingerprint(target.read_bytes()))
    return result


def static_selection(dest, bundle, api, info, files, data, stats):
    def digest(path):
        value = files.get(str(path.relative_to(dest)), '')
        if not re.fullmatch('[0-9a-f]{64}', value):
            raise ValueError('Missing runtime file: '+str(path))
        return value

    def read(path):
        raw = path.read_bytes()
        if fingerprint(raw) != digest(path):
            raise ValueError('Changed during inspection: '+str(path))
        return raw

    manifest = dest/'matlab/runtime.sha256'
    runtime_manifest(read(manifest), files, stats['normalized'])
    extension = info['extension']
    gateway = bundle/('multi_mex.'+extension)
    if (bundle/'Release'/gateway.name).exists():
        raise ValueError('Unexpected nested Release gateway.')
    common = dict(release='R'+info['release'], extension=extension, gateway=digest(gateway),
                  classHash=digest(dest/'matlab/@multi/multi.m'))
    local = recovery_object(read(bundle/'libis-local-build.json'))
    for key, value in dict(common, scope='local-only', architecture=info['arch'], api=api).items():
        if local.get(key) != value:
            raise ValueError('Local build mismatch: '+key)
    providers = selection_providers(bundle, data, extension)
    expected = dict(common, runtimeHash=digest(manifest))
    if extension != 'mexw64':
        expected['providers'] = {key: value[1] for key,value in providers.items()}
    if recovery_object(read(bundle/'libis-build.json')) != expected:
        raise ValueError('MEX, runtime or provider identity mismatch.')
    stats['selection'] = (api, providers)


def verify_selection(args, info, tree, *, load, stats):
    copies, fixed = ordered_copies(tree)
    data = selection_data(tree, fixed, args)
    prefix = 'mex-R'+info['release']+'-'+info['extension']+'-'
    for dest in copies:
        if dest.is_symlink() or dest.resolve() != dest:
            raise ValueError('Linked version directory.')
        api = 'R2018a' if (dest/'build'/(prefix+'R2018a')).is_dir() else 'R2017b'
        bundle = dest/'build'/(prefix+api)
        if not (bundle/'libis-build.json').is_file():
            continue
        stats['normalized'] = {}
        files = managed_runtime(dest, stats)
        static_selection(dest, bundle, api, info, files, data, stats)
        if load:
            args.options = dict(selectionAPI=api)
            try:
                worker(args, 'start', dest)
            finally:
                args.options = {}
            if managed_runtime(dest, stats) != files:
                raise ValueError('Runtime changed during verification.')
        return dest, files, data
    raise ValueError('No matching local MEX for this MATLAB release and platform.')


def purge_idle(dest, names):
    check_idle_gateways(dest, names)
    if sys.platform.startswith('linux'):
        paths = [str(dest/name) for name in names if Path(name).name.startswith(('multi_mex.mexgl','multi_mex.mexa'))]
        if paths:
            result = subprocess.run(['fuser', '--', *paths], capture_output=True, timeout=30)
            if result.returncode != 1 or result.stderr.strip() or result.stdout.strip():
                raise ValueError('MEX in use or file use unknown.')
        return
    if os.name == 'nt':
        import ctypes
        from ctypes import wintypes
        kernel = ctypes.WinDLL('kernel32', use_last_error=True)
        create = kernel.CreateFileW
        create.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, ctypes.c_void_p,
                           wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE]
        create.restype = wintypes.HANDLE
        kernel.CloseHandle.argtypes = [wintypes.HANDLE]
        for name in names:
            if Path(name).name == 'multi_mex.mexw64':
                handle = create(str(dest/name), 0x10000, 0, None, 3, 0, None)
                if handle == ctypes.c_void_p(-1).value:
                    raise ValueError('MEX in use or file use unknown.')
                kernel.CloseHandle(handle)


def check_management_target(tree):
    # Check before launching MATLAB and again under the lock before each use.
    if (not tree or not tree.is_absolute() or any(c in str(tree) for c in ('\r', '\n', os.pathsep))
            or tree.is_symlink() or not tree.is_dir() or tree.resolve() != tree):
        raise ValueError('Specify an existing absolute, unlinked directory.')


def manage_copy(args, info, approval=None, *, preparing=False):
    """Inspect under setup.lock. Recompute the same plan after MATLAB confirmation."""
    tree = args.dest
    check_management_target(tree)
    if info['active'] or info['gateway'] or info['setup'] or info.get('multi'):
        raise ValueError("Save and clear multi values and run libis('stop') first.")
    before = selection_files(info)
    launcher, config = before
    journal = selection_record(launcher)
    if journal.exists() or journal.is_symlink():
        raise ValueError('Resolve interrupted setup first.')
    if not all(before.values()):
        raise ValueError('Missing launcher or configuration. Run setup first.')
    old = recovery_object(before[config])
    root = old.get('root')
    if (not isinstance(root, str) or not Path(root).is_absolute() or os.pathsep in root
            or type(old.get('fixed')) is not bool or not isinstance(old.get('dll'), str)):
        raise ValueError('Invalid selection. Run setup first.')
    if old['dll'] and (not Path(old['dll']).is_absolute() or os.pathsep in old['dll']):
        raise ValueError('Invalid DLL directory.')
    if preparing and not args.check:
        raise ValueError('Preparation requires inspection mode.')
    report = args.check or approval is None
    stats = {}
    selected = Path(root).resolve()
    if args.action == 'purge':
        dest = tree
        if not selected.is_dir():
            raise ValueError('Cannot verify current selection. Select a valid tree first.')
        if (dest.is_relative_to(selected) or selected.is_relative_to(dest)
                or any(p.samefile(selected) for p in (dest, *dest.parents))
                or any(p.samefile(dest) for p in selected.parents)
                or launcher.is_relative_to(dest) or not os.access(dest.parent, os.W_OK)):
            raise ValueError('Protected copy. Select another tree first or check permissions.')
        if report:
            check_references(info, dest)
        files = managed_runtime(dest, stats)
        if report:
            purge_idle(dest, files)
            print('PURGE: synced files may also disappear on other devices.')
        data = None
    else:
        if before[launcher] != (ROOT/'libis.m').read_bytes():
            raise ValueError('Launcher differs from source. Run setup first.')
        load = args.check and not preparing
        dest, files, data = verify_selection(args, info, tree, load=load, stats=stats)
        # MATLAB requests a static plan before prompting. The CLI prompts directly.
        check = "libis('select',folder,'check')" if preparing else 'select --check --dest PATH'
        if report and not load and old == data:
            print(f'Selection unchanged. Load not tested. Use {check} to verify.')
            if preparing:
                print('LIBIS_PLAN=unchanged')
            return
        if report:
            if not load:
                print(f'Static checks only. Cancel and use {check} for a MATLAB load test.')
                print('Previous root:', root, 'fixed:', old['fixed'], 'DLL:', old['dll'] or '(system)')
                print('If startup fails, stop libis and select the previous folder and profile again.')
            print('SELECT:', tree, 'DLL:', data['dll'] or '(system)')
    size = stats['bytes']
    if report:
        print('Current:', root, 'Target:', dest, 'Files:', sum(v != 'dir' for v in files.values()), 'Bytes:', size)
    plan = [fingerprint(stats['receipt']), stats.get('selection'), args.action, info['release'], info['extension'], info['arch'], str(config), str(dest), data, files, size,
            *[fingerprint(v) for v in before.values()]]
    token = fingerprint(json.dumps(plan, sort_keys=True).encode())
    if args.check:
        print('LIBIS_PLAN='+token)
        return
    if approval is None:
        if args.mode != 'console':
            raise InstallationCancelled('Cancelled.')
        return token
    if not approval or approval != token:
        raise ValueError('Selection or target changed. Review again.')

    def guard():
        if args.action == 'purge':
            check_references(info, dest)
        for path, value in before.items():
            require_unchanged(path, value)
        require_unchanged(journal, None)
        require_unchanged(receipt(dest).with_suffix('.pending'), None)
        if dest.is_symlink() or dest.resolve() != dest:
            raise ValueError('Target changed.')

    if args.action == 'purge':
        remove_copy(dest, verified=(files, stats['receipt']), guard=guard)
        print('Removed:', dest)
    else:
        guard()
        require_unchanged(receipt(dest), stats['receipt'])
        replace(config, before[config], json.dumps(data, ensure_ascii=False).encode())
        print('Selected:', tree, 'Run libis(\'start\') and check status before purging the old copy.')


def canonical_action(action):
    if action in COMMANDS['retired']:
        raise ValueError("Add or remove libis('start') in your own startup.m.")
    return COMMANDS['aliases'].get(action, action)


def execute(args):
    args.action = canonical_action(args.action)
    if args.action == 'update':
        return update(args, worker(args, 'probe'))
    if args.action == 'build':
        worker(args, 'build')
        worker(args, 'start')
        return
    if args.action == 'start':
        info = worker(args, 'start', args.dest or ROOT)
        if args.summary:
            print_status(info, True)
        return info
    if args.action in COMMANDS['placement']:
        info = worker(args, 'probe')
        before = selection_files(info, recover=True) if args.action == 'setup' else None
        copy_runtime(args, info)
        if before:
            select_copy(args, before)
        return
    if args.action == 'status':
        info = worker(args, 'status')
        print_status(info, args.summary)
        return
    if args.action == 'uninstall':
        info = worker(args, 'status')
        dest = installed_destination(args, info)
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
    args.action = canonical_action(args.action)
    # Only placement and recovery need a separate environment probe.
    operation = {'build': 'check', 'status': 'status', 'start': 'start'}.get(args.action, 'probe')
    target = args.dest if operation == 'start' else ROOT
    info = worker(args, operation, target or ROOT)
    if args.action == 'status':
        print_status(info, False)
    if args.action == 'setup':
        recover_selection(selection_files(info), inspect_only=True)
    if args.action in COMMANDS['placement']:
        destination = choose_destination(args, info)
        if args.dest is None:
            prepare_parent(destination.parent, check=True)
        kind, saved, _ = placement_journal(args, info, destination.resolve())
        if kind == 'refresh':
            recover_refresh(args, info, destination.resolve(), saved, inspect_only=True)
        if kind == 'install':
            raise ValueError('Interrupted copy. Review '+str(recovery_paths(destination.resolve())[1]))
        if destination.is_dir() and not destination.is_symlink():
            refresh_inventory(destination.resolve(), args.overwrite)
        elif args.dest is not None or destination.parent.exists():
            new_destination(destination)
    if args.action in ('uninstall', 'update'):
        dest = installed_destination(args, info)
        record, pending = recovery_paths(dest)
        if pending.exists() or pending.is_symlink():
            if args.action == 'update':
                recover_update(dest, record, pending, inspect_only=True)
            raise ValueError('Inspect pending operation: '+str(pending))
        checked_copy(dest)
        if args.action == 'uninstall':
            check_references(worker(args, 'status'), dest)
        else:
            registered(info, dest)
    if args.action == 'copy':
        worker(args, 'start', ROOT)
    if args.action in COMMANDS['build'] and operation == 'probe':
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
            data = pending.read_bytes()
            try:
                state = recovery_object(data)
            except ValueError as error:
                # A legacy plain path is valid only for its own receipt.
                legacy = Path(os.fsdecode(data))
                if legacy.is_absolute() and receipt(legacy).with_suffix('.pending') == pending and data == os.fsencode(legacy):
                    continue
                raise ValueError('Inspect invalid recovery record: '+str(pending)) from error
            if state.get('operation') != args.action:
                continue
            if state.get('source') != str(ROOT) or state.get('default') is False:
                continue
            name = state.get('destination')
            if (state.get('default') is not True or not isinstance(name, str)
                    or not Path(name).is_absolute() or str(Path(name).resolve()) != name
                    or recovery_paths(Path(name))[1] != pending):
                raise ValueError('Inspect mismatched recovery record: '+str(pending))
            matches.append((Path(name), data))
        if not matches:
            return False
        if len(matches) != 1:
            raise ValueError('Select the interrupted operation with --dest.')
        selected, snapshot = matches[0]
        dest = existing_destination(selected)
        if dest != selected:
            raise ValueError('Recovery destination changed.')
    if dest.is_relative_to(ROOT) or ROOT.is_relative_to(dest):
        raise ValueError('Expected a separate runtime directory.')
    record, pending = recovery_paths(dest)
    if not args.dest and (pending.is_symlink() or not pending.is_file() or pending.read_bytes() != snapshot):
        raise ValueError('Recovery record changed: '+str(pending))
    if not pending.exists() and not pending.is_symlink():
        return False
    args.phase = 'offline recovery'
    recover = recover_removal if args.action == 'uninstall' else recover_update
    result = recover(dest, record, pending, inspect_only=args.check, snapshot=None if args.dest else snapshot)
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


def request_destination(args):
    interactive = args.mode == 'console' and sys.stdin.isatty()
    if args.mode == 'gui':
        raise ValueError('Use --console or --check with --dest.')
    if not interactive and (not args.check or not args.dest):
        raise InstallationCancelled('Use an interactive --console or --check with --dest.')
    if args.dest is None:
        try:
            value = input(f'Absolute folder for {args.action} (Enter cancels): ').strip()
        except EOFError:
            value = ''
        if not value:
            raise InstallationCancelled('Cancelled.')
        args.dest = Path(value)
    check_management_target(args.dest)


def console_management(args, lock):
    # Never hold setup.lock while the user considers a deletion.
    args.options = environment(args)
    with exclusive(lock):
        info = worker(args, 'probe')
        token = manage_copy(args, info)
    if not token:
        return
    try:
        answer = input(f"Type '{args.action}' to confirm (Enter cancels): ")
    except EOFError:
        answer = ''
    if answer != args.action:
        raise InstallationCancelled('Cancelled.')
    with exclusive(lock):
        current = worker(args, 'probe')
        if current != info:
            raise ValueError('Session changed. Review again.')
        manage_copy(args, current, token)


def main(argv):
    from_matlab = argv == ['--from-matlab']
    context = None
    if from_matlab:
        argv = json.loads(os.environ.pop('LIBIS_MATLAB_COMMAND', '[]'))
        if isinstance(argv, dict):
            context, argv = argv, argv['args']
    if not from_matlab:
        pos = 1 if len(argv) > 1 and argv[1] == 'help' and argv[0] in profiles() else 0
        if argv[pos:pos+1] == ['help']:
            return show_help([*argv[:pos], '--help', *argv[pos+1:]])
    if not from_matlab and any(x in ('-h', '--help') for x in argv):
        return show_help(argv)
    args = parse(argv, defer_detection=True)
    action = canonical_action(args.action)
    if args.dry_run:
        target = args.preview_destination if args.parent else args.dest
        option = 'overwrite' if args.overwrite else 'summary' if args.summary else ''
        print(args.profile, args.action, args.mode, target or ('(selected)' if args.selected else '(default)'),
              args.release or ('(auto)' if args.action in COMMANDS['build'] else ''),
              option if from_matlab or not option else '--'+option)
        return
    args.action = action
    terminal_management = action in COMMANDS['confirm'] and not from_matlab
    if terminal_management:
        try:
            request_destination(args)
        except InstallationCancelled as error:
            raise SystemExit(str(error)) from None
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
        if terminal_management:
            return console_management(args, folder.parent/'setup.lock')
        with ExitStack() as locks:
            locks.enter_context(exclusive(folder.parent/'setup.lock'))
            if offline_recovery(args):
                return
            if args.action in COMMANDS['build'] or args.action in COMMANDS['placement']:
                # Apply the same gate to --check and to copying an existing build.
                check_inputs(args)
            args.phase = 'environment'
            if args.action in COMMANDS['confirm']:
                if not context or (not context.get('approval') and not args.check):
                    raise ValueError('Missing MATLAB session information or approval.')
                # The calling MATLAB supplies its session directly, without a probe.
                check_release(args, context['info'])
                load = args.action == 'select' and args.check and not context.get('preparing')
                args.options = environment(args) if load or args.profile != 'auto' else {}
                return manage_copy(args, context['info'], context['approval'],
                                   preparing=context.get('preparing', False))
            if args.profile == 'auto':
                args.profile = detect()
            args.options = environment(args)
            if args.selected:
                args.options['selected'] = True
            logging.info('MATLAB=%s CMake=%s options=%s destination=%s', args.matlab,
                         shutil.which('cmake'), args.options, args.dest)
            if args.action in COMMANDS['build']:
                build = ROOT/'build'
                build.mkdir(exist_ok=True)
                locks.enter_context(exclusive(build/'.libis-setup.lock'))
            args.phase = 'preflight' if args.check else args.action
            if args.check:
                return preflight(args)
            # Interactive start/status return their own result before the console wait.
            if from_matlab or args.action not in ('start', 'status') or args.mode == 'batch':
                execute(args)
        logging.info('batch checks complete')
        if args.mode != 'batch' and not from_matlab:
            op = 'status' if args.action in ('status', 'uninstall') else 'start'
            worker(args, op, ROOT if args.action == 'uninstall' else args.dest or ROOT,
                   interactive=True)
    except InstallationCancelled as error:
        logging.info('%s', error)
        print(error)
        raise SystemExit(1) from None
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

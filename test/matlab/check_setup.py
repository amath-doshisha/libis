# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise setup without running MATLAB or touching personal startup files."""
from contextlib import ExitStack, redirect_stderr
import io
import ast
import json
import os
from pathlib import Path
import sys
import subprocess
import shutil
import re
import shlex
from unittest.mock import Mock
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'setup'))
import setup as app


# A crash fixture may start PowerShell several times to inspect real file ACLs.
CRASH_TIMEOUT = 120 if os.name == 'nt' else 10


class Safety(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name).resolve()
        mock = patch.object(Path, 'home', return_value=self.home)
        mock.start()
        self.addCleanup(mock.stop)
        self.dest = self.home/"試験 user's copy"
        self.path = self.home/'startup.m'
        self.info = dict(userpath=str(self.home), startups=[], active=False,
                         setup='', gateway='', release='test', arch='test')

    @patch.object(app.sys, 'platform', 'darwin')
    @patch.object(app.subprocess, 'run')
    def test_mac_prompt_and_gateway_guard(self, run):
        for profile in ('macos', 'macos-brew'):
            args = app.parse([profile, 'copy', '--gui'])
            run.return_value = Mock(returncode=0, stdout='\n')
            with patch('builtins.input', side_effect=AssertionError), self.assertRaises(app.InstallationCancelled):
                app.choose_destination(args, self.info)
            run.return_value = Mock(returncode=0, stdout=str(self.home)+'\n')
            target = self.home/'libis'/app.LIBIS_VERSION
            self.assertEqual(app.choose_destination(args, self.info), target)
            run.return_value = Mock(returncode=1)
            with patch('builtins.input', return_value='') as ask:
                self.assertEqual(app.choose_destination(args, self.info), target)
                ask.assert_called_once()
            run.side_effect = PermissionError('Folder picker blocked')
            with patch('builtins.input', return_value='q') as ask, self.assertRaises(app.InstallationCancelled):
                app.choose_destination(args, self.info)
            ask.assert_called_once()
            run.side_effect = None
        name = 'multi_mex.mexmaca64'
        (self.home/name).touch()
        for code, out, err in [(0,b'123',b''), (1,b'',b'warning'), (2,b'',b'')]:
            run.return_value = Mock(returncode=code, stdout=out, stderr=err)
            with self.assertRaises(ValueError):
                app.check_idle_gateways(self.home, [name])
        run.return_value = Mock(returncode=1, stdout=b'', stderr=b'')
        app.check_idle_gateways(self.home, [name])

    def test_startup(self):
        original = b'\xef\xbb\xbf% custom\r\n'
        data = app.edit(original, self.dest)
        self.assertIn(b"user''s", data)
        self.assertEqual(app.edit(data, self.dest), data)
        self.assertEqual(app.edit(data, None), original)
        for bad in (b'% libis begin', b'% libis end', data+data,
                    data.replace(b'    addpath', b'user_code\n    addpath')):
            with self.assertRaises(ValueError):
                app.edit(bad, None)

    def test_old_block(self):
        root = Path.home()/'Documents'/'MATLAB'/'libis'
        base = str(root/'matlab'/'bin').replace("'", "''")
        old = ("% libis begin\n% managed by libis automation\n"
               "if ~strcmp(getenv('LIBIS_SKIP_STARTUP'),'1')\n"
               f"    addpath('{base}');\n    libis_setup('local','R2018a');\n"
               "end\n% libis end\n").encode()
        self.assertEqual(app.edit(old, None), b'')
        new = app.edit(old, root)
        self.assertIn(b"~/Documents/MATLAB/libis", new)
        self.assertEqual(app.edit(new, None), b'')
        self.assertNotIn(b'uninstall', app.edit(b'', root/'source'))

    def test_conflicts(self):
        for changes in (dict(userpath=''), dict(userpath=os.pathsep.join([str(self.home)]*2)),
                        dict(startups=[str(self.dest)])):
            with self.assertRaises(ValueError):
                app.startup(dict(self.info, **changes))
        self.path.with_suffix('.p').touch()
        with self.assertRaises(ValueError):
            app.startup(self.info)

    def startup_snapshot(self, info, dest):
        p = app.startup(info)
        before = p.read_bytes() if p.exists() else None
        after = app.edit(before or b'', dest, before is None)
        return dict(path=str(p), before=app.fingerprint(before), after=app.fingerprint(after))

    def test_interrupted_selection(self):
        args = app.parse(['linux','setup','--dest',str(self.dest)])
        launcher = self.home/'libis.m'
        config = self.home/'libis.json'
        child = """
import os, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import setup as app
home = Path(sys.argv[2])
Path.home = staticmethod(lambda: home)
args = app.parse(['linux', 'setup', '--dest', sys.argv[3]])
original = app.replace
def crash(path, before, after):
    original(path, before, after)
    if path.name == sys.argv[4]:
        os._exit(77)
app.replace = crash
app.select_copy(args, app.selection_files(dict(userpath=str(home))))
"""
        def interrupt(name):
            result = subprocess.run([sys.executable, '-B', '-c', child, str(app.HERE),
                                     str(self.home), str(args.dest), name], timeout=CRASH_TIMEOUT)
            self.assertEqual(result.returncode, 77)

        for old in (None, b'old'):
            if old:
                launcher.write_bytes(old)
            interrupt('libis.m')
            new = launcher.read_bytes()
            journal = app.selection_record(launcher)
            saved = journal.read_bytes()
            with patch.object(app, 'worker', return_value=self.info):
                app.preflight(app.parse(['linux', 'setup', '--check']))
                self.assertEqual(launcher.read_bytes(), new)
                self.assertEqual(journal.read_bytes(), saved)
                launcher.write_bytes(b'user edit')
                with self.assertRaisesRegex(ValueError, 'changed'):
                    app.preflight(app.parse(['linux', 'setup', '--check']))
                self.assertEqual(journal.read_bytes(), saved)
            with self.assertRaisesRegex(ValueError, 'changed'):
                app.selection_files(self.info, recover=True)
            self.assertEqual(launcher.read_bytes(), b'user edit')
            launcher.write_bytes(new)
            self.assertEqual(app.selection_files(self.info, recover=True)[launcher], old)

        interrupt('libis.json')
        saved = config.read_bytes()
        app.selection_files(self.info, recover=True)
        self.assertEqual(config.read_bytes(), saved)
        self.assertEqual(launcher.read_bytes(), (app.ROOT/'libis.m').read_bytes())
        self.assertFalse(app.selection_record(launcher).exists())

    def test_changed(self):
        self.path.write_bytes(b'newer')
        with self.assertRaises(ValueError):
            app.replace(self.path, b'old', b'overwrite')
        self.assertEqual(self.path.read_bytes(), b'newer')

    def test_shared_option_scopes(self):
        # Independent expected sets for the two entry points.
        placement = {'copy', 'install', 'setup'}
        permitted = {'dest': placement | {'select', 'purge', 'update', 'uninstall', 'start'},
                     'fresh': {'status'}, 'parent': placement, 'overwrite': placement}
        actions = set(app.COMMANDS['actions'])
        with redirect_stderr(io.StringIO()):
            for action in sorted(actions):
                for flag, allowed in permitted.items():
                    argv = ['linux', action, '--dry-run', '--'+flag]
                    if flag in ('parent', 'dest'):
                        argv.append(str(self.home))
                    with self.subTest(action=action, flag=flag):
                        if action in allowed:
                            self.assertTrue(getattr(app.parse(argv), flag))
                        else:
                            with self.assertRaises(SystemExit):
                                app.parse(argv)

    def test_args(self):
        with redirect_stderr(io.StringIO()), patch.dict(os.environ, LIBIS_MATLAB_STABLE=''):
            for args in ('status --release=', 'build --release 2026b', 'setup --release latest', 'copy --dest relative',
                         'start --batch --gui', 'disable --dest relative'):
                with self.assertRaises(SystemExit):
                    app.parse(['linux']+args.split())

    def test_missing_runtime_receipt(self):
        record = app.receipt(self.dest)
        record.parent.mkdir(exist_ok=True)
        data = json.dumps({str(Path(n)): 'a'*64 for n in
                           ('matlab/runtime.sha256','matlab/@multi/multi.m','matlab/bin/libis_setup.m')}).encode()
        record.write_bytes(data)
        self.assertEqual(app.new_destination(self.dest), self.dest)
        self.assertEqual(record.read_bytes(), data)
        pending = record.with_suffix('.pending')
        pending.write_bytes(os.fsencode(self.dest))
        with self.assertRaises(ValueError):
            app.new_destination(self.dest, archive=True)
        pending.unlink()
        self.dest.mkdir()
        with self.assertRaises(ValueError):
            app.new_destination(self.dest, archive=True)
        self.dest.rmdir()
        self.assertEqual(record.read_bytes(), data)
        app.new_destination(self.dest, archive=True)
        self.assertFalse(record.exists())
        copies = list(record.parent.glob('previous-receipt-*/'+record.name))
        self.assertEqual([f.read_bytes() for f in copies], [data])
        record.write_bytes(b'{}')
        with self.assertRaises(ValueError):
            app.new_destination(self.dest, archive=True)
        self.assertEqual(record.read_bytes(), b'{}')

    def test_drive_resume_after_tags_arrive(self):
        tag = '11111111-1111-4111-8111-111111111111'
        (self.home/app.DRIVE_TAG).write_text(tag)
        args = app.parse(['linux', 'setup', '--release', 'R2026b', '--dest', str(self.dest)])
        info = dict(self.info, release='2026b')
        calls = []

        def run(args, op, root=None):
            calls.append(op)
            if op == 'copy':
                (self.dest/'matlab').mkdir(parents=True)
                (self.dest/'matlab'/'file').write_bytes(b'original')
            if op == 'start':
                (self.dest/app.DRIVE_TAG).write_text(tag)
                if calls.count('start') == 1:
                    raise RuntimeError('interrupted')
                (self.dest/'matlab'/app.DRIVE_TAG).write_text(tag)

        with patch.object(app, 'worker', side_effect=run):
            with self.assertRaisesRegex(RuntimeError, 'interrupted'):
                app.copy_runtime(args, info)
            record, pending = app.recovery_paths(self.dest)
            saved = record.read_bytes()
            self.assertEqual(json.loads(pending.read_bytes())['phase'], 'receipt')
            item = self.dest/'matlab'/'file'
            item.write_bytes(b'edited')
            with self.assertRaisesRegex(ValueError, 'Copy changed'):
                app.copy_runtime(args, info)
            self.assertTrue(pending.exists())
            item.write_bytes(b'original')
            app.copy_runtime(args, info)
        self.assertEqual(calls, ['build', 'copy', 'start', 'start'])
        self.assertFalse(pending.exists())
        self.assertEqual(record.read_bytes(), saved)
        self.assertEqual((self.dest/app.DRIVE_TAG).read_text(), tag)
        stats = dict(bytes=0)
        app.checked_copy(self.dest, stats)
        self.assertEqual(stats['bytes'], len(b'original'))
        (self.dest/'.extra').touch()
        with self.assertRaisesRegex(ValueError, 'Copy has changed'):
            app.checked_copy(self.dest)

    def test_drive_marker_scope(self):
        self.dest.mkdir()
        tag = self.dest/app.DRIVE_TAG
        tag.write_text('11111111-1111-4111-8111-111111111111')
        self.assertIn(tag.name, app.inventory(self.dest))
        marker = self.home/app.DRIVE_TAG
        marker.write_bytes(tag.read_bytes())
        self.assertEqual(app.inventory(self.dest), {})
        tag.write_bytes(b'x'*36)
        with self.assertRaises(ValueError):
            app.inventory(self.dest)
        tag.unlink()
        tag.mkdir()
        with self.assertRaises(ValueError):
            app.inventory(self.dest)
        tag.rmdir()
        if os.name != 'nt':
            tag.symlink_to(marker)
            with self.assertRaises(ValueError):
                app.inventory(self.dest)

    def test_receipt(self):
        self.dest.mkdir()
        record = app.receipt(self.dest)
        record.parent.mkdir()
        item = self.dest/'file'
        item.write_bytes(b'original')
        if os.name != 'nt':
            self.path.touch()
            (self.dest/'link').symlink_to(self.path)
        record.write_text(json.dumps(app.inventory(self.dest)))
        item.write_bytes(b'changed')
        with self.assertRaises(ValueError):
            app.remove_copy(self.dest)
        self.assertEqual(item.read_bytes(), b'changed')
        item.write_bytes(b'original')
        app.remove_copy(self.dest)
        self.assertFalse(self.dest.exists())
        if os.name != 'nt':
            self.assertTrue(self.path.exists())


    def test_exact_restore_and_permissions(self):
        with patch.object(app, 'worker', return_value=self.info):
            app.select_copy(app.parse(['linux','setup','--dest',str(self.dest)]), app.selection_files(self.info))
            app.select_copy(app.parse(['linux','setup','--dest',str(self.dest)]), app.selection_files(self.info))
            self.assertFalse(self.path.exists())
            for original in (b'', b'% custom', b'\xef\xbb\xbf% line\r\n% no newline'):
                self.path.write_bytes(original)
                if os.name != 'nt':
                    self.path.chmod(0o640)
                app.select_copy(app.parse(['linux','setup','--dest',str(self.dest)]), app.selection_files(self.info))
                self.assertEqual(self.path.read_bytes(), original)
                if os.name != 'nt':
                    self.assertEqual(self.path.stat().st_mode & 0o777, 0o640)
            data = app.edit(b'% first', self.dest)+b'keep_me()\n'
            self.assertEqual(app.edit(data, None), b'% first\nkeep_me()\n')

    def test_lock(self):
        path = self.home/'lock'
        with app.exclusive(path):
            with self.assertRaises(ValueError), app.exclusive(path):
                self.fail('Concurrent access')
        with app.exclusive(path):
            self.assertTrue(path.exists())

    def test_interruption(self):
        for stop in ('copy', 'receipt'):
            dest = self.home/stop
            args = app.parse(['linux', 'copy', '--dest', str(dest)])

            def session(args, op):
                dest.mkdir()
                (dest/'example').touch()
                if stop == 'copy':
                    raise KeyboardInterrupt()
                app.receipt(dest).write_bytes(b'conflict')

            with patch.object(app, 'worker', side_effect=session):
                with self.assertRaises((KeyboardInterrupt, ValueError)):
                    app.copy_runtime(args, self.info)
                with self.assertRaisesRegex(ValueError, 'Interrupted'):
                    app.copy_runtime(args, self.info)
            self.assertTrue((dest/'example').exists())
            self.assertTrue(app.receipt(dest).with_suffix('.pending').exists())

    def make_copy(self):
        self.dest.mkdir()
        (self.dest/'file').write_bytes(b'old')
        record = app.receipt(self.dest)
        record.parent.mkdir()
        record.write_text(json.dumps(app.inventory(self.dest)))
        return record

    def tag(self, folder):
        (folder/app.DRIVE_TAG).write_text('11111111-1111-4111-8111-111111111111')

    def test_drive_marker_disappears(self):
        self.dest.mkdir()
        self.tag(self.home)
        self.tag(self.dest)
        read = Path.read_bytes
        def disappear(path):
            if path == self.dest/app.DRIVE_TAG:
                path.unlink()
            return read(path)
        with patch.object(Path, 'read_bytes', disappear):
            self.assertEqual(app.inventory(self.dest), {})

    def test_drive_uninstall(self):
        record = self.make_copy()
        self.tag(self.home)
        self.tag(self.dest)
        rename = Path.rename
        def move(path, target):
            result = rename(path, target)
            if path == self.dest:
                self.tag(target.parent)
            return result
        with patch.object(Path, 'rename', move):
            app.remove_copy(self.dest)
        self.assertFalse(record.exists() or self.dest.exists())
        self.assertFalse(list(self.home.glob('.libis-remove-*')))
        self.assertTrue((self.home/app.DRIVE_TAG).exists())

    def test_drive_retiring_folder(self):
        self.dest.mkdir()
        self.tag(self.dest)
        marker = self.dest/app.DRIVE_TAG
        with self.assertRaises(ValueError):
            app.remove_empty_folder(self.dest)
        self.tag(self.home)
        extra = self.dest/'private'
        extra.write_bytes(b'personal')
        with self.assertRaises(ValueError):
            app.remove_empty_folder(self.dest)
        self.assertTrue(marker.exists())
        extra.unlink()
        marker.write_bytes(b'personal')
        with self.assertRaises(ValueError):
            app.remove_empty_folder(self.dest)
        self.assertEqual(marker.read_bytes(), b'personal')
        self.tag(self.dest)
        unlink = Path.unlink
        calls = []
        def recreate(path, **kw):
            unlink(path, **kw)
            if not calls:
                self.tag(self.dest)
            calls.append(path)
        with patch.object(Path, 'unlink', recreate):
            app.remove_empty_folder(self.dest)
        self.assertEqual(calls, [marker, marker])

    def test_partial_removal(self):
        record = self.make_copy()
        with patch.object(Path, 'unlink', side_effect=PermissionError()), self.assertRaises(PermissionError):
            app.remove_copy(self.dest)
        self.assertTrue(record.exists())
        self.assertEqual(next(self.home.glob('.libis-remove-*/runtime/file')).read_bytes(), b'old')

    def test_auto_start_switch(self):
        root = self.home/'libis'/app.LIBIS_VERSION
        root.mkdir(parents=True)
        prop = root.parent/'prop.json'
        off = b'{"enable":false,"extra":1}'
        prop.write_bytes(off)
        app.select_copy(app.parse(['linux','setup','--dest',str(root)]), app.selection_files(self.info))
        self.assertEqual(prop.read_bytes(), off)
        data = app.edit(b'', root)
        self.assertLess(data.index(b'prop.json'), data.index(b'addpath('))
        base = root/'matlab/bin'
        folder = app.launcher_payload(base, None)[0]
        old = data.replace('\n'.join(app.startup_body(base,None)).encode(),
                           '\n'.join(app.unified_startup(base,folder,legacy=True)).encode())
        initial = data.replace('\n'.join(app.startup_body(base,None)).encode(),
                               '\n'.join(app.unified_startup(base,folder,copied=False)).encode())
        self.assertNotEqual(initial,data)
        self.assertEqual(app.edit(initial,root),data)
        self.assertNotIn(b'prop.json',old)
        self.assertEqual(app.edit(old,root),data)

    def test_latest_startup(self):
        parent = self.home/'libis'
        root = parent/'1.1.0-dev.2'
        base = root/'matlab/bin'
        for dll in (None, self.home/'installed/x64-windows/bin'):
            data = app.edit(b'% personal\n', root, dll=dll)
            self.assertIn(b'% libis unified ', data)
            self.assertIn(b"libis('start');", data)
            old = data.replace('\n'.join(app.startup_body(base,dll)).encode(),
                               '\n'.join(app.previous_startup(base,dll)).encode())
            self.assertEqual(app.edit(old,root,dll=dll), data)
            folder, source, config = app.launcher_payload(base,dll)
            self.assertEqual(source, (app.ROOT/'libis.m').read_bytes())
            self.assertEqual(json.loads(config)['parent'], str(parent))
            self.assertFalse(folder.exists())
            self.assertEqual(app.edit(data, None), b'% personal\n')
            previous = data.replace('\n'.join(app.startup_body(base, dll)).encode(),
                                    '\n'.join(app.startup_body(base, dll, fixed=True)).encode())
            self.assertNotIn(b'% libis unified ', previous)
            self.assertEqual(app.edit(previous, root, dll=dll), data)
            with self.assertRaises(ValueError):
                app.edit(data.replace(b'libis(', b'changed('), None)
            self.path.write_bytes(data)
            info = dict(self.info, startups=[str(self.path)])
            self.assertTrue(app.registered(info, parent/'1.10.0'))
            self.assertFalse(app.registered(info, parent/'other'))
            self.assertFalse(app.registered(info, self.home/'elsewhere/libis/1.10.0'))
        for fixed in (parent, parent/'1.2', parent/'rev123', self.home/'1.0.0'):
            self.assertNotIn(b'% libis unified ', app.edit(b'', fixed))

    def test_msvc_startup_provider(self):
        dll = self.home/'installed/x64-windows/bin'
        dll.mkdir(parents=True)
        args = app.parse(['windows-msvc','setup','--batch'])
        with patch.dict(os.environ, VCPKG_ROOT=str(self.home)):
            self.assertIsNone(app.dll_directory(args))
            for name in ('gmp-10.dll','mpfr-6.dll'):
                (dll/name).touch()
            data = app.edit(b'% personal\n', self.dest, dll=app.dll_directory(args))
        self.assertIn(str(dll).encode(), data)
        self.assertEqual(data.count(b"setenv('PATH',libisPreviousStartupPath{2});"), 2)
        self.assertEqual(app.edit(data, None), b'% personal\n')
        with self.assertRaises(ValueError):
            app.edit(data.replace(b'x64-windows', b'other'), None)

    def test_worker_directory_release(self):
        locked = PermissionError()
        locked.winerror = 32
        for errors, count in (([locked, None], 2), ([locked]*61, 61), ([PermissionError()], 1)):
            with patch.object(app.tempfile, 'TemporaryDirectory') as factory, patch.object(app.time, 'sleep') as sleep:
                cleanup = factory.return_value.cleanup
                cleanup.side_effect = errors
                with ExitStack() as stack:
                    if errors[-1] is not None:
                        stack.enter_context(self.assertRaises(PermissionError))
                    with app.worker_directory() as folder:
                        self.assertEqual(folder, factory.return_value.name)
                self.assertEqual(cleanup.call_count, count)
                self.assertEqual(sleep.call_count, count-1)

    def test_mex_only_refresh(self):
        info = dict(release='2026b', extension='mexa64')
        folder = Path('build/mex-R2026b-mexa64-R2018a')
        mex = str(folder/'multi_mex.mexa64')
        local = str(folder/'libis-local-build.json')
        new = self.home/'candidate'
        for root in (self.dest, new):
            (root/folder).mkdir(parents=True)
            (root/mex).write_bytes(b'identical')
            (root/folder/'libis-build.json').write_text('{}')
            (root/local).write_text(json.dumps(dict(createdUTC=root.name, gateway='same')))
        def selection():
            return set(app.mex_refresh_files(info,self.dest,new,app.inventory(self.dest),app.inventory(new)))
        self.assertEqual(selection(), {mex})
        (new/local).write_text(json.dumps(dict(createdUTC='now', gateway='changed')))
        self.assertEqual(selection(), {mex, local})
        (self.dest/local).write_text('broken')
        self.assertEqual(selection(), {mex, local})
        (new/folder/'libis-build.json').unlink()
        with self.assertRaises(ValueError):
            selection()

    def test_existing_runtime(self):
        for profile in (app.HERE/'profiles').glob('*.json'):
            for action in ('setup','copy','install'):
                self.assertTrue(app.parse([profile.stem,action,'--release','R2026b','--overwrite']).overwrite)
        with redirect_stderr(io.StringIO()):
            for flags in (['setup','--registered'], ['uninstall','--overwrite']):
                with self.assertRaises(SystemExit):
                    app.parse(['linux',*flags,'--release','R2026b'])
        args = app.parse(['linux','copy','--dest',str(self.dest)])
        info = dict(self.info, release='2026b', extension='mexa64')
        common = Path('matlab/@multi/multi.m')
        marker = Path('matlab/runtime.sha256')
        folder = Path('build/mex-R2026b-mexa64-R2018a')
        gateway = folder/'multi_mex.mexa64'
        foreign = Path('build/mex-R2026b-mexw64-R2018a/multi_mex.mexw64')
        def populate(dest, data):
            for name in (common, marker, Path('matlab/bin/libis_setup.m'), gateway,
                         folder/'libis-build.json', folder/'libis-local-build.json'):
                f = dest/name
                f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes((app.ROOT/marker).read_bytes() if name == marker else data)
        populate(self.dest,b'old')
        (self.dest/foreign).parent.mkdir()
        (self.dest/foreign).write_bytes(b'foreign')
        receipt = app.receipt(self.dest)
        receipt.parent.mkdir(exist_ok=True)
        receipt.write_text(json.dumps(app.inventory(self.dest)))
        def session(args, op, root=None):
            if op == 'copy':
                populate(args.dest,b'new')
            if op == 'start' and root == self.dest and fail:
                raise ValueError('verify failed')
        with patch.object(app,'worker',side_effect=session):
            fail = True
            with self.assertRaisesRegex(ValueError,'verify failed'):
                app.copy_runtime(args,info)
            self.assertEqual((self.dest/gateway).read_bytes(),b'old')
            app.checked_copy(self.dest)
            fail = False
            app.copy_runtime(args,info)
            self.assertEqual((self.dest/gateway).read_bytes(),b'new')
            self.assertEqual((self.dest/common).read_bytes(),b'old')
            self.assertEqual((self.dest/foreign).read_bytes(),b'foreign')
            app.checked_copy(self.dest)
            (self.dest/marker).write_bytes(b'different')
            with self.assertRaisesRegex(ValueError,'Different runtime'):
                app.copy_runtime(args,info)
            args.overwrite = True
            app.copy_runtime(args,info)
            self.assertEqual((self.dest/common).read_bytes(),b'new')
            self.assertEqual((self.dest/foreign).read_bytes(),b'foreign')
            (self.dest/'READY').touch()
            with self.assertRaises(ValueError):
                app.copy_runtime(args,info)

    def test_update(self):
        record = self.make_copy()
        self.tag(self.home)
        self.tag(self.dest)
        args = app.parse(['linux', 'update', '--dest', str(self.dest), '--release', 'R2026b'])

        def session(args, op, root=None):
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'file').write_bytes(b'new')
                self.tag(args.dest)
            if op == 'start' and root == self.dest and fail:
                raise ValueError('switch failed')

        with patch.object(app, 'worker', side_effect=session):
            fail = True
            with self.assertRaisesRegex(ValueError, 'switch failed'):
                app.update(args, self.info)
            self.assertEqual((self.dest/'file').read_bytes(), b'old')
            fail = False
            app.update(args, self.info)
            self.assertEqual((self.dest/'file').read_bytes(), b'new')
            self.assertEqual(json.loads(record.read_bytes()), app.inventory(self.dest))
            (self.dest/'added').touch()
            with self.assertRaisesRegex(ValueError, 'changed'):
                app.update(args, self.info)

    def test_registered_update(self):
        self.make_copy()
        self.path.write_bytes(app.edit(b'', self.dest))
        self.info['startups'] = [str(self.path)]
        args = app.parse(['linux', 'update', '--release', 'R2026b', '--dest', str(self.dest)])
        calls = []

        def session(args, op, root=None):
            calls.append(op)
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'file').write_bytes(b'new')
            if op == 'verify':
                self.assertEqual(root, self.dest)
                if fail:
                    raise ValueError('automatic startup failed')

        with patch.object(app, 'worker', side_effect=session):
            fail = True
            with self.assertRaisesRegex(ValueError, 'automatic startup'):
                app.update(args, self.info)
            self.assertEqual((self.dest/'file').read_bytes(), b'old')
            app.checked_copy(self.dest)
            fail = False
            app.update(args, self.info)
            self.assertEqual(calls, ['build', 'copy', 'start', 'verify']*2)
            self.assertEqual((self.dest/'file').read_bytes(), b'new')

    def test_refresh_late_failure(self):
        dest = self.home/'libis'/app.LIBIS_VERSION
        prop = dest.parent/'prop.json'
        info = dict(self.info, release='2026b', extension='mexa64')
        def populate(path, value):
            for name in ('matlab/runtime.sha256','matlab/@multi/multi.m','matlab/bin/libis_setup.m'):
                target = path/name
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(value)
        def session(args, op, root=None):
            if op == 'copy':
                populate(args.dest, b'new')
                (args.dest/'extra').mkdir()
                (args.dest/'extra/file').write_bytes(b'new')
            elif op == 'start':
                self.tag(root/'extra')
        self.tag(self.home)
        populate(dest, b'old')
        record, pending = app.recovery_paths(dest)
        record.parent.mkdir()
        record.write_text(json.dumps(app.inventory(dest)))
        original = app.inventory(dest)
        real = app.replace
        def interrupt(path, before, after):
            if path == record or (fail == 'verified' and path == pending and before):
                if fail == 'edit':
                    (dest/'matlab/@multi/multi.m').write_bytes(b'personal edit')
                raise OSError('late failure')
            real(path, before, after)
        with patch.object(app, 'worker', side_effect=session), patch.object(app, 'replace', side_effect=interrupt):
            for action in ('install','setup','copy'):
                args = app.parse(['linux',action,'--dest',str(dest),'--overwrite'])
                for fail in ('verified','receipt'):
                    with self.subTest(action=action, fail=fail):
                        with self.assertRaisesRegex(OSError, 'late failure'):
                            app.copy_runtime(args, info)
                        self.assertFalse(self.path.exists() or prop.exists() or pending.exists())
                        self.assertEqual(app.inventory(dest), original)
                        app.checked_copy(dest)
            fail = 'edit'
            with self.assertRaisesRegex(ValueError, 'Preserve'):
                app.copy_runtime(args, info)
            self.assertEqual((dest/'matlab/@multi/multi.m').read_bytes(), b'personal edit')
            self.assertTrue(pending.exists())

    def test_recovery_changed_during_scan(self):
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        before = app.inventory(self.dest)
        receipt = record.read_bytes()
        for action, recover in [('update',app.recover_update), ('uninstall',app.recover_removal)]:
            work = self.home/('.libis-update-test' if action=='update' else '.libis-remove-test')
            work.mkdir()
            old = work/('previous' if action=='update' else 'runtime')
            self.dest.rename(old)
            for change in ('replace','remove','receipt','link'):
                if change == 'link' and os.name == 'nt':
                    continue
                state = dict(operation=action, phase='saved', work=str(work), destination=str(self.dest),
                             original=before, candidate={'other':'new'})
                pending.write_text(json.dumps(state))
                record.write_bytes(receipt)
                def scan(folder):
                    if change == 'replace':
                        pending.write_bytes(b'new')
                    elif change == 'receipt':
                        record.write_bytes(b'{}')
                    elif pending.exists():
                        pending.unlink()
                        if change == 'link':
                            pending.symlink_to(record)
                    return before
                with self.subTest(action=action, change=change), patch.object(app,'inventory',side_effect=scan):
                    with self.assertRaises(ValueError):
                        recover(self.dest, record, pending)
                    self.assertTrue(old.exists() and not self.dest.exists())
                    if change == 'replace':
                        self.assertEqual(pending.read_bytes(), b'new')
                pending.unlink(missing_ok=True)
            old.rename(self.dest)

    def test_refresh_crashes(self):
        child = """
import os, sys, json
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import setup as app
home, point = Path(sys.argv[2]), sys.argv[3]
dest = home/'copy'
Path.home = classmethod(lambda cls: home)
def session(args, op, root=None):
    if op == 'copy':
        for name in app.inventory(dest):
            if (dest/name).is_file():
                (args.dest/name).parent.mkdir(parents=True,exist_ok=True)
                (args.dest/name).write_bytes(b'new')
    if op == 'start' and root == dest and point == 'started':
        os._exit(48)
real, rename = app.replace, Path.rename
def save(path, before, data):
    real(path, before, data)
    if point == (json.loads(data)['phase'] if path.suffix == '.pending' else 'receipt'):
        os._exit(48)
def move(src, dst):
    result = rename(src, dst)
    if (point == 'backup' and src.is_relative_to(dest)) or (point == 'moved' and dst.is_relative_to(dest)):
        os._exit(48)
    return result
app.worker, app.replace, Path.rename = session, save, move
args = app.parse(['linux','copy','--dest',str(dest)] + sys.argv[4:])
app.copy_runtime(args, dict(release='2026b', extension='mexa64'))
"""
        for flags in ([], ['--overwrite']):
            for point in ('prepared', 'backup', 'moved', 'started', 'verified', 'receipt'):
                home = Path(tempfile.mkdtemp(dir=self.home))
                dest = home/'copy'
                with self.subTest(point=point, flags=flags), patch.object(Path, 'home', return_value=home):
                    bundle = 'build/mex-R2026b-mexa64-R2018a/'
                    for name in ('matlab/runtime.sha256','matlab/@multi/multi.m','matlab/bin/libis_setup.m',
                                 bundle+'multi_mex.mexa64',bundle+'libis-build.json',bundle+'libis-local-build.json'):
                        f = dest/name
                        f.parent.mkdir(parents=True, exist_ok=True)
                        f.write_bytes((app.ROOT/name).read_bytes() if name.endswith('.sha256') else b'old')
                    record, pending = app.recovery_paths(dest)
                    record.parent.mkdir()
                    record.write_text(json.dumps(app.inventory(dest)))
                    proc = subprocess.run([sys.executable,'-B','-c',child,str(app.HERE),str(home),point,*flags],
                                          timeout=CRASH_TIMEOUT)
                    self.assertEqual(proc.returncode, 48)
                    args = app.parse(['linux','copy','--dest',str(dest),*flags])
                    info = dict(release='2026b', extension='mexa64')
                    saved = pending.read_bytes()
                    before = app.inventory(home)
                    with self.assertRaises(ValueError):
                        app.recover_refresh(args, info, dest, saved, inspect_only=True)
                    self.assertEqual(app.inventory(home), before)
                    if point == 'prepared':
                        state = json.loads(saved)
                        names = state['selected']
                        for value in (None, [], names+names, ['../other']):
                            broken = dict(state, selected=value)
                            if value is None:
                                del broken['selected']
                            raw = json.dumps(broken).encode()
                            pending.write_bytes(raw)
                            for inspect in (True, False):
                                with self.assertRaisesRegex(ValueError, 'Interrupted refresh'):
                                    app.recover_refresh(args, info, dest, raw, inspect_only=inspect)
                            self.assertEqual(pending.read_bytes(), raw)
                        pending.write_bytes(saved)
                    if point == 'receipt':
                        extra = dest/'user'
                        extra.touch()
                        with self.assertRaises(ValueError):
                            app.copy_runtime(args, info)
                        self.assertTrue(extra.exists())
                        extra.unlink()
                        with patch.object(app,'worker',side_effect=AssertionError):
                            app.copy_runtime(args, info)
                        app.checked_copy(dest)
                        self.assertFalse(pending.exists())
                    elif point == 'prepared':
                        self.assertFalse(app.recover_refresh(args, info, dest, saved))
                        app.checked_copy(dest)
                    else:
                        with self.assertRaisesRegex(ValueError,'Interrupted refresh'):
                            app.copy_runtime(args, info)
                        self.assertEqual(app.inventory(home), before)

    def test_crash_recovery(self):
        # Exit a child at actual journal writes, bypassing all exception handlers.
        child = """
import os, sys, json
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0, sys.argv[1])
import setup as app
home, stage = Path(sys.argv[2]), sys.argv[3]
dest = home/'copy'
def session(args, op, root=None):
    if op == 'copy':
        args.dest.mkdir()
        (args.dest/'data').write_bytes(b'new')
real = app.replace
def save(path, before, data):
    real(path, before, data)
    point = json.loads(data)['phase'] if path.suffix == '.pending' else 'receipt'
    if stage == point:
        os._exit(47)
with patch.object(Path, 'home', return_value=home):
    app.worker, app.replace = session, save
    args = app.parse(['linux','update','--dest',str(dest),'--release','R2026b'])
    app.update(args, {'startups': []})
"""
        for stage in ('copy', 'prepared', 'saved', 'switched', 'verified', 'receipt'):
            home = self.home/stage
            dest = home/'copy'
            dest.mkdir(parents=True)
            (dest/'data').write_bytes(b'old')
            with self.subTest(stage=stage), patch.object(Path, 'home', return_value=home):
                record = app.receipt(dest)
                record.parent.mkdir()
                record.write_text(json.dumps(app.inventory(dest)))
                process = subprocess.run([sys.executable, '-B', '-c', child, str(app.HERE),
                                          str(home), stage], timeout=CRASH_TIMEOUT)
                self.assertEqual(process.returncode, 47)
                pending = record.with_suffix('.pending')
                original = pending.read_bytes()
                app.recover_update(dest, record, pending, inspect_only=True)
                self.assertEqual(original, pending.read_bytes())
                if stage == 'switched':
                    extra = dest/'user'
                    extra.touch()
                    with self.assertRaises(ValueError):
                        app.recover_update(dest, record, pending)
                    self.assertTrue(extra.exists())
                    extra.unlink()
                app.recover_update(dest, record, pending)
                self.assertFalse(pending.exists())
                app.checked_copy(dest)
                self.assertEqual((dest/'data').read_bytes(), b'new' if stage == 'receipt' else b'old')

    def test_comment_references(self):
        self.info['startups'] = str(self.path)
        for text in ('% libis_setup removed', 'x=1; % libis_setup', '%{\nlibis_setup\n%}'):
            self.path.write_text(text)
            app.check_references(self.info, self.dest)
        for text in ("disp('100%'); libis_setup", "libis_setup('local')", '%{\nlibis_setup'):
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                app.check_references(self.info, self.dest)

    def test_shared_startup_parser(self):
        self.info['startups'] = [str(self.path)]
        for text in ("%{\nlibis_setup\n%}\n", "disp('libis_setup removed')",
                     'disp("libis_setup removed") % libis_setup', "% libis_setup"):
            self.path.write_text(text)
            app.check_references(self.info, self.dest)
            self.assertFalse(app.registered(self.info, self.dest))
            app.edit(self.path.read_bytes(), self.dest)
        for text in ("disp('100%'); libis_setup", "feval('libis_setup')"):
            self.path.write_text(text)
            for op in (app.registered, app.check_references):
                with self.assertRaises(ValueError):
                    op(self.info, self.dest)
            with self.assertRaises(ValueError):
                app.edit(self.path.read_bytes(), self.dest)

    def test_markers(self):
        self.info['startups'] = [str(self.path)]
        block = app.edit(b'', self.dest).decode().splitlines()
        for nl in ('\r\n', '\n', '\r'):
            data = nl.join('  '+line for line in block).encode()
            self.path.write_bytes(data)
            self.assertTrue(app.registered(self.info, self.dest))
            self.assertEqual(app.edit(data, None), b'')
            with self.assertRaises(ValueError):
                app.check_references(self.info, self.dest)
        for lines in (block[:-1], block[1:], block+block, block[:3]+['x=1;']+block[4:]):
            self.path.write_text('\n'.join(lines))
            for op in (app.registered, app.check_references):
                with self.assertRaises(ValueError):
                    op(self.info, self.dest)
            with self.assertRaises(ValueError):
                app.edit(self.path.read_bytes(), None)

    def test_default_recovery_identity(self):
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        args = app.parse(['linux', 'update', '--check'])
        state = dict(operation='update', source=str(app.ROOT), default=True, destination=str(self.dest))
        for bad in [dict(state, default=v) for v in ('false', 1, None)] + [
                dict(state, destination=str(self.home/'other')), dict(state, destination='relative')]:
            data = json.dumps(bad).encode()
            pending.write_bytes(data)
            with self.assertRaisesRegex(ValueError, 'mismatched'):
                app.offline_recovery(args)
            self.assertEqual(pending.read_bytes(), data)
        pending.write_text(json.dumps(state))
        other = self.home/'other'
        second = app.recovery_paths(other)[1]
        second.write_text(json.dumps(dict(state, destination=str(other))))
        with self.assertRaisesRegex(ValueError, 'Select the interrupted'):
            app.offline_recovery(args)
        second.unlink()
        def substitute(path):
            pending.write_bytes(b'{}')
            return path
        with patch.object(app, 'existing_destination', side_effect=substitute), self.assertRaisesRegex(ValueError, 'changed'):
            app.offline_recovery(args)
        self.assertEqual(pending.read_bytes(), b'{}')
        app.checked_copy(self.dest)

    def test_offline_update(self):
        self.make_copy()
        record = app.receipt(self.dest)
        pending = record.with_suffix('.pending')
        for missing in ('matlab', 'cmake'):
            work = self.home/('.libis-update-'+missing)
            work.mkdir()
            state = dict(operation='update', default=missing == 'cmake', source=str(app.ROOT),
                         destination=str(self.dest), work=str(work), phase='saved',
                         original=app.inventory(self.dest), candidate={'file': 'new'})
            pending.write_text(json.dumps(state))
            self.dest.rename(work/'previous')
            args = ['update', '--release', 'R2026b']
            if not state['default']:
                args += ['--dest', str(self.dest)]
            with patch.object(app, 'environment', side_effect=FileNotFoundError(missing)) as env, \
                    patch.object(app, 'detect') as detect, patch.object(app, 'worker') as session:
                with self.assertRaisesRegex(ValueError, 'Recovery required'):
                    app.main(args+['--check'])
                self.assertFalse(self.dest.exists())
                with self.assertRaisesRegex(ValueError, 'Previous copy preserved'):
                    app.main(args)
                env.assert_not_called()
                detect.assert_not_called()
                session.assert_not_called()
            self.assertFalse(pending.exists())
            app.checked_copy(self.dest)

    def test_removal_crashes(self):
        child = """
import os, sys, json
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0, sys.argv[1])
import setup as app
home, stop = Path(sys.argv[2]), sys.argv[3]
save, unlink = app.replace, Path.unlink
def journal(path, before, data):
    save(path, before, data)
    if json.loads(data)['phase'] == stop:
        os._exit(43)
def interrupt(path, *args, **kwargs):
    unlink(path, *args, **kwargs)
    if stop == 'partial' and path.parent.name == 'runtime':
        os._exit(43)
with patch.object(Path, 'home', return_value=home):
    app.replace, Path.unlink = journal, interrupt
    app.remove_copy(home/'copy', default=True)
"""
        for stage in ('prepared', 'saved', 'deleting', 'partial', 'deleted'):
            home = self.home/stage
            dest = home/'copy'
            dest.mkdir(parents=True)
            for name in ('one', 'two'):
                (dest/name).write_bytes(b'original')
            with self.subTest(stage=stage), patch.object(Path, 'home', return_value=home):
                record = app.receipt(dest)
                record.parent.mkdir()
                record.write_text(json.dumps(app.inventory(dest)))
                proc = subprocess.run([sys.executable, '-B', '-c', child, str(app.HERE),
                                       str(home), stage], timeout=CRASH_TIMEOUT)
                self.assertEqual(proc.returncode, 43)
                pending = record.with_suffix('.pending')
                if stage == 'deleted':
                    self.tag(home)
                    self.tag(Path(json.loads(pending.read_bytes())['work']))
                args = app.parse(['uninstall'])
                self.assertTrue(pending.exists())
                if stage == 'partial':
                    staged = next(home.glob('.libis-remove-*/runtime'))
                    self.assertEqual(len(list(staged.iterdir())), 1)
                    (staged/'personal').touch()
                    with self.assertRaisesRegex(ValueError, 'Partial removal'):
                        app.offline_recovery(args)
                    self.assertTrue((staged/'personal').exists())
                    self.assertTrue(pending.exists() and record.exists())
                    with self.assertRaises(ValueError):
                        app.new_destination(dest)
                elif stage == 'deleted':
                    self.assertTrue(app.offline_recovery(args))
                    self.assertFalse(record.exists() or pending.exists())
                    self.assertEqual(app.new_destination(dest), dest)
                else:
                    with self.assertRaisesRegex(ValueError, 'Previous copy preserved'):
                        app.offline_recovery(args)
                    self.assertFalse(pending.exists())
                    app.checked_copy(dest)

    def test_output_and_transpose(self):
        self.info['startups'] = [str(self.path)]
        for text in ("fprintf(1,'libis_setup removed')", "fprintf('%s','libis_setup')",
                     "a=b'; % libis_setup removed", "a=b.'; % libis_setup", "a=x(1)'; % libis_setup",
                     """fprintf(2,"%s", "libis_setup")"""):
            self.path.write_text(text)
            app.edit(self.path.read_bytes(), self.dest)
            app.check_references(self.info, self.dest)
            self.assertFalse(app.registered(self.info, self.dest))
        for text in ("x=b'; libis_setup('local')", "fprintf('%s',feval('libis_setup'))",
                     "fprintf(1,'done'); libis_setup"):
            with self.assertRaises(ValueError):
                app.edit(text.encode(), self.dest)

    def test_deleted_startup_stays_deleted(self):
        args = app.parse(['linux', 'install', '--dest', str(self.dest)])
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        state = dict(operation='install', source=str(app.ROOT), destination=str(self.dest),
                     release=self.info['release'], arch=self.info['arch'], requested=args.release,
                     startup=self.startup_snapshot(self.info, self.dest),
                     files=app.inventory(self.dest), backup=None)
        for phase in ('registered', 'verified'):
            data = json.dumps(dict(state, phase=phase)).encode()
            pending.write_bytes(data)
            with patch.object(app, 'worker') as worker, self.assertRaisesRegex(ValueError, 'Recovery stopped'):
                app.copy_runtime(args, self.info)
            worker.assert_not_called()
            self.assertFalse(self.path.exists())
            self.assertEqual(pending.read_bytes(), data)

    def test_recovery_objects(self):
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        original = record.read_bytes()
        inventory = app.inventory(self.dest)
        for raw in (b'{"operation":1,"operation":2}', b'{"files":{"a":1,"a":2}}',
                    b'[]', b'null', b'{', b'not a path'):
            with self.subTest(raw=raw):
                pending.write_bytes(raw)
                with self.assertRaises(ValueError):
                    app.recovery_object(raw)
                for action, recover in [('update', app.recover_update), ('uninstall', app.recover_removal)]:
                    for check in (True, False):
                        args = app.parse(['linux', action] + (['--check'] if check else []))
                        with self.assertRaises(ValueError):
                            app.offline_recovery(args)
                        with self.assertRaises(ValueError):
                            recover(self.dest, record, pending, inspect_only=check)
                for action in app.COMMANDS['placement']:
                    args = app.parse(['linux', action])
                    with self.assertRaises(ValueError):
                        app.read_install_state(raw, args, self.info, self.dest, pending)
                self.assertEqual((pending.read_bytes(), record.read_bytes(), app.inventory(self.dest)),
                                 (raw, original, inventory))
        pending.write_bytes(os.fsencode(self.dest))
        self.assertFalse(app.offline_recovery(app.parse(['linux', 'update'])))
        pending.write_bytes(os.fsencode(self.home))
        with self.assertRaises(ValueError):
            app.offline_recovery(app.parse(['linux', 'update']))

    def test_destination_parity(self):
        default = self.home/'libis'/app.LIBIS_VERSION
        default.mkdir(parents=True)
        other = self.home/'libis'/'1.0.0'
        other.mkdir()
        for action in ('uninstall', 'update'):
            for flags in ([], ['--check']):
                args = app.parse(['linux', action]+flags)
                self.assertEqual(app.installed_destination(args, self.info), default)
                args.dest = other
                self.assertEqual(app.installed_destination(args, self.info), other)
        self.dest.mkdir()
        for parent in (self.home, default, default.parent, self.dest):
            args = app.parse(['linux', 'copy', '--parent', str(parent), '--check'])
            expected = app.choose_destination(args, self.info)
            with patch('builtins.input', return_value=str(parent)) as prompt:
                self.assertEqual(app.choose_destination(app.parse(['linux', 'copy']), self.info), expected)
                prompt.assert_called_once()
        for invalid in (other, Path('relative'), self.home/'missing'):
            with patch('builtins.input', return_value=str(invalid)), self.assertRaises(ValueError):
                app.choose_destination(app.parse(['linux', 'copy']), self.info)

    def test_profile_files_only(self):
        folder = self.home/'profiles'
        folder.mkdir()
        (folder/'fake.json').mkdir()
        (folder/'real.json').write_text('{}')
        with patch.object(app, 'HERE', self.home), redirect_stderr(io.StringIO()):
            self.assertEqual(app.parse(['real', 'status']).profile, 'real')
            for name in ('fake', 'unknown', 'linux'):
                with self.assertRaises(SystemExit):
                    app.parse([name, 'status'])

    def test_invalid_install_records(self):
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        args = app.parse(['linux', 'install', '--dest', str(self.dest)])
        self.path.write_bytes(b'% personal')
        settings = self.startup_snapshot(self.info, self.dest)
        state = dict(operation='install', destination=str(self.dest), source=str(app.ROOT),
                     release=self.info['release'], arch=self.info['arch'], requested=args.release,
                     startup=settings, files=app.inventory(self.dest), backup=None, phase='receipt')
        variants = [{k: v for k, v in state.items() if k != key} for key in state]
        variants += [dict(state, startup={k: v for k, v in settings.items() if k != key})
                     for key in settings]
        for key, value in [('startup', []), ('backup', 1), ('files', []), ('files', {}),
                           ('files', {'../bad': 'dir'}), ('files', {'file': 0}),
                           ('phase', 'building'), ('phase', 'registered'), ('phase', []),
                           ('release', 'other'), ('arch', None), ('requested', 1),
                           ('destination', 'other'), ('source', 'other'), ('operation', 'update'),
                           ('startup', dict(settings, before=[])),
                           ('startup', dict(settings, after='not-a-hash'))]:
            variants.append(dict(state, **{key: value}))
        bad = [b'{', b'null', b'[]', b'\xff', b'{"phase":0,'+json.dumps(state).encode()[1:]]
        bad += [json.dumps(item).encode() for item in variants]
        original = record.read_bytes()
        for data in bad:
            with self.subTest(data=data[:80]), patch.object(app, 'worker') as worker, \
                    patch.object(app, 'replace') as write:
                pending.write_bytes(data)
                with self.assertRaisesRegex(ValueError, 'Recovery stopped'):
                    app.copy_runtime(args, self.info)
                worker.assert_not_called()
                write.assert_not_called()
                self.assertEqual(pending.read_bytes(), data)
                self.assertEqual(record.read_bytes(), original)
                self.assertEqual(self.path.read_bytes(), b'% personal')
                self.assertEqual(app.inventory(self.dest), state['files'])

    def test_backup_integrity(self):
        record = self.make_copy()
        args = app.parse(['linux', 'setup', '--release', 'R2026b', '--dest', str(self.dest)])
        self.path.write_bytes(b'% original')
        backup = self.home/'startup-test.bak'
        settings = self.startup_snapshot(self.info, self.dest)
        self.path.write_bytes(app.edit(self.path.read_bytes(), self.dest))
        state = dict(operation='setup', destination=str(self.dest), source=str(app.ROOT),
                     release=self.info['release'], arch=self.info['arch'], requested=args.release,
                     startup=settings, files=app.inventory(self.dest), backup=str(backup), phase='registered')
        pending = record.with_suffix('.pending')
        saved = json.dumps(state).encode()
        pending.write_bytes(saved)
        for value in (None, b'% changed'):
            if value is not None:
                backup.write_bytes(value)
            with patch.object(app, 'worker') as worker, self.assertRaisesRegex(ValueError, 'Recovery stopped'):
                app.copy_runtime(args, self.info)
            worker.assert_not_called()
            self.assertEqual(pending.read_bytes(), saved)
        # Even an intact legacy backup cannot authorize editing startup.m.
        backup.write_bytes(b'% original')
        with patch.object(app, 'worker') as worker, self.assertRaisesRegex(ValueError, 'Recovery stopped'):
            app.copy_runtime(args, self.info)
        worker.assert_not_called()
        self.assertEqual(pending.read_bytes(), saved)

    def test_initial_crash(self):
        child = """
import sys, os, json
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,sys.argv[1])
import setup as app
home, action, stop = Path(sys.argv[2]), sys.argv[3], sys.argv[4]
dest = home/'copy'
info = dict(userpath=str(home), startups=[], release='test', arch='test')
def worker(args, operation, root=None):
    if operation == 'copy':
        dest.mkdir()
        (dest/'data').write_bytes(b'original')
        if stop == 'raw':
            os._exit(45)
    if operation == 'start' and stop == 'after_verify':
        os._exit(45)
    return info
save = app.replace
def interrupt(path, before, data):
    save(path, before, data)
    point = json.loads(data)['phase'] if path.suffix == '.pending' else path.suffix
    if point == stop:
        os._exit(45)
with patch.object(Path,'home',return_value=home):
    app.worker, app.replace = worker, interrupt
    app.execute(app.parse(['linux',action,'--release','R2026b','--dest',str(dest)]))
"""
        for action, stop in [('copy','raw'), ('copy','copied'), ('copy','.json'),
                             ('install','copied'), ('install','receipt'), ('install','after_verify'),
                             ('setup','building'), ('setup','copying'), ('setup','verified')]:
            home = self.home/(action+stop)
            home.mkdir()
            dest = home/'copy'
            path = home/'startup.m'
            path.write_bytes(b'% personal')
            with self.subTest(action=action, stop=stop), patch.object(Path, 'home', return_value=home):
                proc = subprocess.run([sys.executable, '-B', '-c', child, str(app.HERE), str(home),
                                       action, stop], timeout=CRASH_TIMEOUT)
                self.assertEqual(proc.returncode, 45)
                record = app.receipt(dest)
                pending = record.with_suffix('.pending')
                saved = pending.read_bytes()
                state = json.loads(saved)
                self.assertEqual(state['operation'], 'copy' if action == 'install' else action)
                if action == 'install':
                    # Older direct callers wrote the alias in their journal.
                    state['operation'] = 'install'
                    pending.write_text(json.dumps(state))
                self.assertIsNone(state['startup'])
                self.assertEqual(path.read_bytes(), b'% personal')
                args = app.parse(['linux', action, '--release', 'R2026b', '--dest', str(dest)])
                info = dict(self.info, userpath=str(home))
                calls = []

                def session(args, op, root=None):
                    calls.append(op)
                    if op == 'copy':
                        dest.mkdir()
                        (dest/'data').write_bytes(b'original')
                    if op == 'verify':
                        self.assertEqual(path.read_text(encoding='utf-8').count(app.BEGIN), 1)
                    return info

                with patch.object(app, 'worker', side_effect=session):
                    if stop == 'raw':
                        with self.assertRaisesRegex(ValueError, 'Interrupted'):
                            app.execute(args)
                        self.assertEqual((dest/'data').read_bytes(), b'original')
                        self.assertEqual(pending.read_bytes(), saved)
                        continue
                    if stop in ('verified', 'receipt', 'copied', 'after_verify'):
                        target = record if stop == 'receipt' else dest/'data'
                        original = target.read_bytes()
                        target.write_bytes(original+b'% edit')
                        with self.assertRaises(ValueError):
                            app.execute(args)
                        self.assertEqual(target.read_bytes(), original+b'% edit')
                        self.assertTrue(pending.exists())
                        target.write_bytes(original)
                    app.execute(args)
                    self.assertFalse(pending.exists())
                    self.assertEqual(calls[-1], 'start')
                    self.assertEqual(path.read_bytes(), b'% personal')
                    if action == 'setup':
                        self.assertEqual(json.loads((home/'libis.json').read_bytes())['root'], str(dest))
                    else:
                        self.assertFalse((home/'libis.json').exists())
                    self.assertEqual(calls.count('copy'), int(stop in ('building','copying')))
                    app.checked_copy(dest)

    def test_permission_parity(self):
        self.path.write_bytes(b'% keep')
        with patch.object(app, 'startup_attributes', side_effect=ValueError('ACL')), \
                patch.object(app, 'worker', return_value=self.info):
            args = app.parse(['linux', 'disable'])
            for check in (app.preflight, app.execute):
                with self.assertRaisesRegex(ValueError, 'startup.m'):
                    check(args)
        self.assertEqual(self.path.read_bytes(), b'% keep')

    def test_preflight_status_and_build(self):
        with patch.object(app, 'worker', return_value=self.info) as worker:
            app.preflight(app.parse(['linux', 'status', '--check']))
            self.assertEqual(worker.call_args.args[1], 'status')
        args = app.parse(['linux', 'build', '--release', 'R2026b'])
        args.options = {}

        def session(cmd, env, cwd, check):
            self.assertEqual(env['LIBIS_SKIP_STARTUP'], '1')
            Path(json.loads(env['LIBIS_REQUEST'])['result']).write_text(json.dumps(self.info))

        with patch.object(subprocess, 'run', side_effect=session):
            for operation in ('check', 'build'):
                app.worker(args, operation)

    def test_standalone_build_workers(self):
        for release in ([], ['--release', 'R2026b']):
            for opts, expected in [(['--check'], ['check']), ([], ['build', 'start'])]:
                args = app.parse(['linux', 'build', *release, *opts])
                with patch.object(app, 'worker', return_value=self.info) as worker:
                    (app.preflight if opts else app.execute)(args)
                    self.assertEqual([c.args[1] for c in worker.call_args_list], expected)

    def test_install_preflight_alias(self):
        args = app.parse(['linux', 'install', '--check', '--dest', str(self.dest)])
        with patch.object(app, 'worker', return_value=self.info) as run, \
                patch.object(app, 'placement_journal', return_value=('new', None, None)):
            app.preflight(args)
        self.assertEqual(args.action, 'copy')
        self.assertEqual([c.args[1] for c in run.call_args_list], ['probe', 'start'])

    def test_terminal_constraints(self):
        for opts in [['start'], ['status', '--check'], ['start', '--selected', '--check']]:
            with self.assertRaises(SystemExit):
                app.parse(['linux', *opts, '--summary'])
        self.assertTrue(app.parse(['linux', 'status', '--release=R2026b']).explicit_release)
        self.assertFalse(app.parse(['linux', 'status']).explicit_release)

    def test_interactive_errors(self):
        for mode in ('console', 'gui'):
            args = app.parse(['linux', 'start', '--'+mode])
            args.options = {}
            for response in ({'failure': 'init error'}, {}, []):
                def launch(cmd, env, cwd):
                    Path(json.loads(env['LIBIS_REQUEST'])['result']).write_text(json.dumps(response))
                    return Mock()
                with patch.object(subprocess, 'Popen', side_effect=launch), self.assertRaises(ValueError):
                    app.worker(args, 'start', interactive=True)

    def test_failure_phase(self):
        args = app.parse(['linux', 'copy', '--dest', str(self.dest)])
        with patch.object(app, 'worker', return_value=self.info), \
             patch.object(app, 'inventory', side_effect=PermissionError()), \
             self.assertRaises(PermissionError):
            app.copy_runtime(args, self.info)
        self.assertEqual(args.phase, 'copy receipt')

    def test_profiles(self):
        profiles = sorted((app.HERE/'profiles').glob('*.json'))
        self.assertEqual(len(profiles), 6)
        for path in profiles:
            profile = path.stem
            spec = json.loads(path.read_bytes())
            script = app.HERE/(profile+('.ps1' if profile == 'windows-msvc' else '.sh'))
            self.assertIn('setup.py" '+profile, script.read_text(encoding='utf-8'))
            for mode in ('gui', 'console', 'batch'):
                args = app.parse([profile, 'setup', '--release', 'R2026b', '--'+mode])
                self.assertEqual(args.mode, mode)
            toolchain = self.home/'scripts/buildsystems/vcpkg.cmake'
            toolchain.parent.mkdir(parents=True, exist_ok=True)
            toolchain.touch()
            with patch.object(app.platform, 'system', return_value=spec['host']), \
                 patch.object(app.shutil, 'which', side_effect=lambda s: s), \
                 patch.dict(os.environ, MSYSTEM=spec.get('shell', ''), MSYSTEM_PREFIX='', VCPKG_ROOT=str(self.home),
                            GMP_ROOT=str(self.home), MPFR_ROOT=str(self.home)):
                self.assertEqual(app.environment(args)['Generator'], spec['generator'])

    def test_pipeline(self):
        self.info["release"] = "2026b"
        calls = []

        real_run = subprocess.run

        def session(command, **kwargs):
            if '-batch' not in command:
                return real_run(command, **kwargs)
            env, check = kwargs['env'], kwargs['check']
            self.assertTrue(check)
            self.assertIn('-batch', command)
            self.assertNotIn('-nojvm', command)
            self.assertNotIn(str(self.dest), command[-1])
            cfg = json.loads(env['LIBIS_REQUEST'])
            op = cfg['operation']
            calls.append(op)
            if op == 'copy':
                dest = Path(cfg['destination'])
                dest.mkdir()
                (dest/'sample').write_bytes(b'example')
            elif op == 'start':
                self.assertEqual(env['LIBIS_SKIP_STARTUP'], '1')
                self.assertFalse(self.path.exists())
            Path(cfg['result']).write_text(json.dumps(self.info))

        with patch.object(app.subprocess, 'run', side_effect=session):
            for action, expected in [
                ('setup', ['probe', 'build', 'copy', 'start']),
                ('uninstall', ['status']),
                ('build', ['build', 'start']),
                ('start', ['start']),
                ('copy', ['probe', 'copy', 'start']),
                ('uninstall', ['status']),
                ('install', ['probe', 'copy', 'start'])]:
                calls.clear()
                extra = [] if action in ('disable', 'build', 'start') else ['--dest', str(self.dest)]
                args = app.parse(['linux', action, '--release', 'R2026b']+extra)
                args.options = {}
                app.execute(args)
                self.assertEqual(calls, expected)

    def management_fixture(self, action):
        folder = self.home/'別 copy'/'libis'
        dest = folder/'1.2.0'
        for name in ('libis.m','matlab/runtime.sha256','matlab/bin/libis_setup.m',
                     'matlab/@multi/multi.m','build/mex-Rtest-test-R2018a/libis-build.json'):
            path = dest/name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b'test')
        if action == 'select':
            bundle = dest/'build/mex-Rtest-test-R2018a'
            deps = bundle/'libis-deps'
            deps.mkdir()
            for lib in ['libgmp.so.10','libmpfr.so.6']:
                (deps/lib).write_bytes(b'test')
            (bundle/'multi_mex.test').write_bytes(b'test')
            digest = app.fingerprint(b'test')
            names = ['matlab/@multi/multi.m','matlab/bin/libis_setup.m','matlab/bin/libis_verify.m']
            names += ['samples/matlab/'+n+'.m' for n in (
                'basic cancellation interval_basics linear_system machine_epsilon matrix_conversion '
                'plot_eigenvalues prescribed_spectrum sample_bidiag_lower sample_bidiag_upper sample_matTN').split()]
            for n in names:
                (dest/n).parent.mkdir(parents=True,exist_ok=True)
                (dest/n).write_bytes(b'test')
            manifest = ''.join(digest+'  '+n+'\n' for n in names).encode()
            (dest/'matlab/runtime.sha256').write_bytes(manifest)
            common = dict(release='Rtest',extension='test',gateway=digest,classHash=digest)
            (bundle/'libis-build.json').write_text(json.dumps(dict(common,
                runtimeHash=app.fingerprint(manifest),providers=dict(gmp=digest,mpfr=digest))))
            (bundle/'libis-local-build.json').write_text(json.dumps(dict(common,
                scope='local-only',architecture='test',api='R2018a')))
        (self.home/'.libis').mkdir()
        app.receipt(dest).write_text(json.dumps(app.inventory(dest)))
        (self.home/'libis.m').write_bytes((app.ROOT/'libis.m').read_bytes())
        cfg = self.home/'libis.json'
        (self.home/'original').mkdir()
        cfg.write_text(json.dumps(dict(root=str(self.home/'original'),fixed=True,dll='')))
        self.info.update(extension='test')
        args = app.parse(['auto',action,'--dest',str(folder if action=='select' else dest),'--check'])
        return args, dest, cfg

    def preview_plan(self, args, *, preparing=False):
        with patch('sys.stdout', new_callable=io.StringIO) as out:
            args.check = True
            app.manage_copy(args,self.info,preparing=preparing)
            args.check = False
            return out.getvalue().split('LIBIS_PLAN=')[-1].strip()

    def test_select_existing(self):
        args, dest, cfg = self.management_fixture('select')
        old = cfg.read_bytes()
        source = app.inventory(dest)
        with patch.object(app,'worker') as worker:
            token = self.preview_plan(args)
            self.assertEqual(cfg.read_bytes(), old)
            self.tag(self.home)
            self.tag(dest)
            app.manage_copy(args,self.info,token)
            worker.assert_called_once_with(args,'start',dest)
            self.assertEqual(json.loads(cfg.read_bytes())['root'],app.matlab_path(dest.parent))
            with patch.object(app,'replace') as save:
                app.manage_copy(args,self.info)
                save.assert_not_called()
            self.assertTrue(all(c.args[1:] == ('start',dest) for c in worker.call_args_list))
            self.assertEqual(app.inventory(dest), source)
            args.dest = dest
            with self.assertRaises(ValueError):
                app.manage_copy(args,self.info)

    def test_select_preparation(self):
        args, dest, config = self.management_fixture('select')
        config.write_text(json.dumps(app.selection_data(dest.parent, False, args)))
        before = config.read_bytes()
        with patch.object(app,'worker') as worker, patch('sys.stdout',new_callable=io.StringIO) as out:
            app.manage_copy(args,self.info,preparing=True)
            self.assertIn('LIBIS_PLAN=unchanged',out.getvalue())
            worker.assert_not_called()
            self.preview_plan(args)
            worker.assert_called_once()
            self.assertEqual(config.read_bytes(),before)
            config.write_text(json.dumps(app.selection_data(self.home,True,args)))
            token = self.preview_plan(args)
            config.write_bytes(before)
            with self.assertRaisesRegex(ValueError,'changed'):
                app.manage_copy(args,self.info,token)

    def test_selection_hints_by_entry_point(self):
        args, dest, config = self.management_fixture('select')
        args.mode = 'console'
        for unchanged in (False, True):
            if unchanged:
                config.write_text(json.dumps(app.selection_data(dest.parent, False, args)))
            for matlab in (False, True):
                args.check = matlab
                with patch('sys.stdout', new_callable=io.StringIO) as out, patch.object(app, 'worker') as worker:
                    app.manage_copy(args, self.info, preparing=matlab)
                    worker.assert_not_called()
                self.assertIn("libis('select',folder,'check')" if matlab else 'select --check --dest PATH',
                              out.getvalue())

    def test_static_selection(self):
        args, dest, config = self.management_fixture('select')
        old = config.read_bytes()
        with patch.object(app,'worker',side_effect=AssertionError('Unexpected MATLAB')):
            token = self.preview_plan(args,preparing=True)
            self.assertEqual(config.read_bytes(),old)
            app.manage_copy(args,self.info,token)
            self.assertEqual(json.loads(config.read_bytes())['root'],app.matlab_path(dest.parent))
            config.write_bytes(old)
            bundle = dest/'build/mex-Rtest-test-R2018a'
            for path in [bundle/'multi_mex.test',bundle/'libis-deps/libgmp.so.10',
                         dest/'matlab/bin/libis_verify.m',bundle/'libis-local-build.json',
                         bundle/'libis-build.json',dest/'matlab/runtime.sha256']:
                with self.subTest(path=path):
                    before = path.read_bytes()
                    path.write_bytes(b'{}')
                    app.receipt(dest).write_text(json.dumps(app.inventory(dest)))
                    with self.assertRaises(ValueError):
                        self.preview_plan(args,preparing=True)
                    self.assertEqual(config.read_bytes(),old)
                    path.write_bytes(before)

    def test_select_failed_load(self):
        args, dest, config = self.management_fixture('select')
        old = config.read_bytes()
        with patch.object(app,'worker',side_effect=ValueError('Cannot load')):
            with self.assertRaisesRegex(ValueError,'Cannot load'):
                self.preview_plan(args)
        self.assertEqual(config.read_bytes(),old)

    def test_purge_revalidation(self):
        args, dest, config = self.management_fixture('purge')
        token = self.preview_plan(args)
        (dest/'libis.m').write_bytes(b'edit')
        app.receipt(dest).write_text(json.dumps(app.inventory(dest)))
        with self.assertRaisesRegex(ValueError,'changed'):
            app.manage_copy(args,self.info,token)
        token = self.preview_plan(args)
        with patch.object(app,'purge_idle',side_effect=ValueError('new user')):
            with self.assertRaisesRegex(ValueError,'new user'):
                app.manage_copy(args,self.info,token)
        def concurrent_edit(*unused):
            config.write_bytes(config.read_bytes()+b' ')
        with patch.object(app,'purge_idle',side_effect=concurrent_edit):
            with self.assertRaisesRegex(ValueError,'changed'):
                app.manage_copy(args,self.info,token)
        self.assertTrue(dest.is_dir())

    def test_management_call_counts(self):
        args, dest, config = self.management_fixture('select')
        with patch.object(app,'worker'), patch.object(app,'inventory',wraps=app.inventory) as scans:
            app.manage_copy(args,self.info,self.preview_plan(args,preparing=True))
            self.assertEqual(scans.call_count,2)
        config.write_text(json.dumps(app.selection_data(self.home/'original',True,args)))
        args.action, args.dest = 'purge', dest
        with patch.object(app,'inventory',wraps=app.inventory) as scans, patch.object(
                app,'check_idle_gateways',wraps=app.check_idle_gateways) as idle:
            app.manage_copy(args,self.info,self.preview_plan(args))
            self.assertEqual(scans.call_count,3)
            self.assertEqual(idle.call_count,2)

    def test_management_release_before_preview_or_commit(self):
        for action in ('select', 'purge'):
            for check in (True, False):
                argv = ['auto', action, '--dest', str(self.home), '--release', 'R2025a']
                request = dict(args=argv + (['--check'] if check else []),
                               info=dict(release='2026b'), approval='' if check else 'token')
                with patch.dict(os.environ, LIBIS_MATLAB_COMMAND=json.dumps(request)), \
                        patch.object(app, 'manage_copy') as manage, \
                        patch.object(app, 'environment') as env:
                    with self.assertRaisesRegex(ValueError, 'release does not match'):
                        app.main(['--from-matlab'])
                    manage.assert_not_called()
                    env.assert_not_called()

    def test_preview_parent_once(self):
        with patch.object(app, 'versioned_destination', wraps=app.versioned_destination) as target:
            app.main(['linux', 'copy', '--parent', str(self.home), '--dry-run'])
            target.assert_called_once_with(self.home)

    def test_select_path(self):
        self.dest.mkdir()
        path = str(self.dest)
        for prefix in ([], ['macos-brew']):
            for suffix in ([], ['--check'], ['--console'], ['--dry-run']):
                short = app.parse([*prefix, 'select', path, *suffix])
                long = app.parse([*prefix, 'select', '--dest', path, '--console',
                                  *[v for v in suffix if v != '--console']])
                self.assertEqual(vars(short), vars(long))
        with redirect_stderr(io.StringIO()):
            for bad in (['select', 'relative'], ['select', path, path],
                        ['select', path, '--dest', path], ['purge', path]):
                with self.assertRaises(SystemExit):
                    app.parse(['linux', *bad])
        with patch.object(app.sys.stdin, 'isatty', return_value=False):
            with self.assertRaises(app.InstallationCancelled):
                app.request_destination(app.parse(['linux', 'select', path]))
            app.request_destination(app.parse(['linux', 'select', path, '--check']))
        self.assertEqual(app.parse(['linux', 'select', path, '--batch']).mode, 'batch')

    def test_select_path_confirmation(self):
        _, dest, cfg = self.management_fixture('select')
        old = cfg.read_bytes()
        args = app.parse(['auto', 'select', str(dest.parent)])
        with patch.object(app.sys.stdin, 'isatty', return_value=True), patch.object(
                app, 'environment', return_value={}), patch.object(app, 'worker', return_value=self.info):
            app.request_destination(args)
            with patch('builtins.input', return_value=''), self.assertRaises(app.InstallationCancelled):
                app.console_management(args, self.home/'lock')
            self.assertEqual(cfg.read_bytes(), old)
            with patch('builtins.input', return_value='select') as prompt:
                app.console_management(args, self.home/'lock')
            prompt.assert_called_once_with("Type 'select' to confirm (Enter cancels): ")
            self.assertEqual(json.loads(cfg.read_bytes())['root'], str(dest.parent))

    def test_console_confirmation(self):
        args, dest, cfg = self.management_fixture('purge')
        args.check = False
        args.mode = 'console'
        lock = self.home/'setup.lock'

        def confirm(prompt):
            self.assertEqual(prompt, "Type 'purge' to confirm (Enter cancels): ")
            with app.exclusive(lock):
                self.assertTrue(dest.exists())
            return 'purge'

        with patch.object(app, 'environment', return_value={}), patch('builtins.input', confirm):
            with patch.object(app, 'worker', side_effect=[self.info, dict(self.info, arch='changed')]):
                with self.assertRaisesRegex(ValueError, 'Session changed'):
                    app.console_management(args, lock)
                self.assertTrue(dest.exists())
            with patch.object(app, 'worker', return_value=self.info) as worker:
                app.console_management(args, lock)
                self.assertEqual(worker.call_count, 2)
                self.assertFalse(dest.exists())

    def test_console_cancel(self):
        args, dest, cfg = self.management_fixture('select')
        old = cfg.read_bytes()
        args.mode = 'console'
        args.check = False
        path, args.dest = args.dest, None
        with patch.object(app.sys.stdin, 'isatty', return_value=True), \
                patch('builtins.input', side_effect=[str(path), '']), \
                patch.object(app, 'environment', return_value={}), \
                patch.object(app, 'worker', return_value=self.info) as worker:
            app.request_destination(args)
            self.assertEqual(args.dest, path)
            with self.assertRaises(app.InstallationCancelled):
                app.console_management(args, self.home/'lock')
            self.assertEqual(worker.call_count, 1)
        self.assertEqual(cfg.read_bytes(), old)

    def test_early_rejection(self):
        with patch.object(app, 'worker') as worker, patch.object(app.sys.stdin, 'isatty', return_value=False):
            for action in app.COMMANDS['confirm']:
                for mode in ['--gui', '--console', '--check', '--batch']:
                    with self.assertRaises((ValueError, SystemExit)):
                        app.main(['linux', action, mode])
            for action in app.COMMANDS['retired']:
                with self.assertRaisesRegex(ValueError, 'startup.m'):
                    app.main(['linux', action, '--dry-run'])
            worker.assert_not_called()

    def test_explicit_session_targets(self):
        with redirect_stderr(io.StringIO()):
            for args in ['status --selected', 'start --fresh', 'start --selected --dest /tmp',
                         'status --fresh --fresh', 'start --selected --selected']:
                with self.assertRaises(SystemExit):
                    app.parse(['linux', *args.split()])
        with patch.object(app, 'environment', return_value={}), patch.object(app, 'worker') as worker:
            app.main(['linux', 'start', '--console', '--selected'])
            self.assertEqual(worker.call_count, 1)
            self.assertTrue(worker.call_args.kwargs['interactive'])
            self.assertTrue(worker.call_args.args[0].options['selected'])
            worker.reset_mock()
            worker.return_value = self.info
            app.main(['linux', 'status', '--fresh'])
            self.assertEqual(worker.call_args.args[1], 'status')

    def test_help_catalogue(self):
        from generate_help import render
        text = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        self.assertEqual(render(text), text)
        for ja in (True, False):
            for matlab in (True, False):
                for full in (True, False):
                    lines = list(app.help_lines(ja, full, matlab))
                    if matlab:
                        self.assertNotIn('--', '\n'.join(lines))
                        self.assertIn("  libis('copy','parent',tempdir,'overwrite','dry-run')", lines)
                    for line in lines:
                        self.assertLessEqual(sum(1+(app.unicodedata.east_asian_width(c) in 'FW')
                                                 for c in line), 80, line)
                    for action in set(app.COMMANDS['actions'])-set(app.COMMANDS['retired']):
                        self.assertIn(action, ' '.join(lines))

    def test_drive_purge_after_preview(self):
        args, dest, cfg = self.management_fixture('purge')
        self.tag(self.home)
        token = self.preview_plan(args)
        for folder in [dest, *dest.rglob('*')]:
            if folder.is_dir():
                self.tag(folder)
        app.manage_copy(args,self.info,token)
        self.assertFalse(dest.exists() or app.receipt(dest).exists())

    def test_purge_confirmed(self):
        args, dest, cfg = self.management_fixture('purge')
        old = cfg.read_bytes()
        token = self.preview_plan(args)
        with self.assertRaises(app.InstallationCancelled):
            app.manage_copy(args,self.info)
        with self.assertRaises(ValueError):
            app.manage_copy(args,self.info,'wrong')
        cfg.write_bytes(old+b' ')
        with self.assertRaises(ValueError):
            app.manage_copy(args,self.info,token)
        cfg.write_bytes(old)
        app.manage_copy(args,self.info,token)
        self.assertFalse(dest.exists())
        self.assertFalse(app.receipt(dest).exists())
        self.assertEqual(cfg.read_bytes(),old)
        self.assertTrue(dest.parent.exists())

    def test_purge_protection(self):
        args, dest, cfg = self.management_fixture('purge')
        old = cfg.read_bytes()
        for value in (b'{', json.dumps(dict(root=str(dest.parent),fixed=False,dll='')).encode()):
            cfg.write_bytes(value)
            with self.assertRaises(ValueError):
                self.preview_plan(args)
        cfg.write_bytes(old)
        with self.assertRaises(ValueError):
            app.manage_copy(args,dict(self.info,active=True))
        with patch.object(app,'check_idle_gateways',side_effect=ValueError('busy')):
            with self.assertRaisesRegex(ValueError,'busy'):
                self.preview_plan(args)
        (dest/'personal').write_bytes(b'user')
        with self.assertRaises(ValueError):
            self.preview_plan(args)
        self.assertEqual((dest/'personal').read_bytes(),b'user')

    def test_selection_rollback(self):
        launcher, config = self.home/'libis.m', self.home/'libis.json'
        self.path.write_bytes(b'% user startup')
        for old in (None, b'old launcher'):
            if old is not None:
                launcher.write_bytes(old)
            config.write_bytes(b'previous')
            args = app.parse(['linux','setup','--dest',str(self.dest)])
            before = app.selection_files(self.info)
            config.write_bytes(b'concurrent edit')
            with self.assertRaisesRegex(ValueError, 'changed'):
                app.select_copy(args, before)
            self.assertEqual(launcher.read_bytes() if launcher.exists() else None, old)
            self.assertEqual(config.read_bytes(), b'concurrent edit')
            self.assertEqual(self.path.read_bytes(), b'% user startup')

    def test_last_successful_tree(self):
        self.path.write_bytes(b'% unchanged')
        entry = self.home/'libis.m'
        entry.write_bytes(b'old launcher')
        def worker(args, op, root=None):
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'data').write_bytes(b'test')
            return self.info
        with patch.object(app,'worker',side_effect=worker):
            for parent in (self.home, self.home/'MATLAB Drive'):
                parent.mkdir(exist_ok=True)
                app.execute(app.parse(['linux','setup','--parent',str(parent),'--batch']))
                cfg = json.loads((self.home/'libis.json').read_bytes())
                self.assertEqual(cfg['root'], str(parent/'libis'))
                self.assertFalse(cfg['fixed'])
                self.assertEqual(entry.read_bytes(), (app.ROOT/'libis.m').read_bytes())
                self.assertFalse((parent/'libis'/'prop.json').exists())
                self.assertEqual(self.path.read_bytes(), b'% unchanged')
        self.assertTrue((self.home/'libis'/app.LIBIS_VERSION/'data').exists())

    def test_common_placement_options(self):
        target = self.home/'libis'/app.LIBIS_VERSION
        target.mkdir(parents=True)
        other = target.parent/'9.0.0'
        other.mkdir()
        profiles = list((app.HERE/'profiles').glob('*.json'))
        self.assertEqual(len(profiles), 6)
        for profile in profiles:
            for action in ('setup', 'copy', 'install'):
                argv = [profile.stem, action]
                for parent in (self.home, target.parent, target):
                    args = app.parse([*argv, '--parent', str(parent), '--overwrite'])
                    self.assertFalse(args.prompt_destination)
                    self.assertEqual(app.choose_destination(args, {}), target)
                for flags in (['--dest',str(other)], ['--parent',str(other)],
                              ['--parent',str(self.home),'--dest',str(target)],
                              ['--overwrite','--overwrite'], ['--check','--dry-run']):
                    with redirect_stderr(io.StringIO()), self.assertRaises((SystemExit,ValueError)):
                        app.parse(argv+flags)
            for action in set(app.COMMANDS['actions'])-set(app.COMMANDS['placement']):
                with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    app.parse([profile.stem,action,'--parent',str(self.home)])
        with patch.object(app,'personal',return_value=target.parent):
            self.assertEqual(app.choose_destination(app.parse(['linux','setup','--batch']),{}),target)

    def test_numbered_destination(self):
        target = self.home/'libis'/app.LIBIS_VERSION
        for doc in ('README.md', 'README.ja.md'):
            self.assertIn('**libis '+app.LIBIS_VERSION+'**', (app.ROOT/doc).read_text(encoding='utf8'))
        for profile in (app.HERE/'profiles').glob('*.json'):
            for action in ('setup', 'copy', 'install'):
                args = app.parse([profile.stem, action, '--gui'])
                for selected in (self.home, target.parent, target):
                    selected.mkdir(exist_ok=True)
                    with patch.object(app, 'select_folder', return_value=str(selected)):
                        self.assertEqual(app.choose_destination(args, self.info), target)
                with patch.object(app, 'select_folder', return_value=''), self.assertRaises(ValueError):
                    app.choose_destination(args, self.info)
                for flags in (['--batch'], ['--check'], ['--dry-run'], ['--dest', str(self.dest)]):
                    args = app.parse([profile.stem, action, *flags])
                    self.assertFalse(args.prompt_destination)
                    self.assertEqual(app.choose_destination(args, self.info), args.dest or target)
        for flags in ([], ['--console']):
            args = app.parse(['linux', 'setup', *flags])
            with patch('builtins.input', return_value='') as ask:
                self.assertEqual(app.choose_destination(args, self.info), target)
                ask.assert_called_once()
            for bad in ('q', 'relative'):
                with patch('builtins.input', return_value=bad), self.assertRaises(ValueError):
                    app.choose_destination(args, self.info)

    def test_destination_preflight_and_cancel(self):
        root = self.home/'libis'
        with patch.object(app, 'worker', return_value=self.info) as worker:
            app.preflight(app.parse(['linux','setup','--check']))
            self.assertFalse(root.exists())
            worker.reset_mock()
            with patch('builtins.input', return_value='q'), self.assertRaises(app.InstallationCancelled):
                app.execute(app.parse(['linux','setup']))
            self.assertFalse(root.exists())
            self.assertEqual([c.args[1] for c in worker.call_args_list], ['probe'])
        old = root/'1.0.0'
        old.mkdir(parents=True)
        with patch('builtins.input', return_value=str(old)), self.assertRaises(ValueError):
            app.choose_destination(app.parse(['linux','setup']), self.info)

    def test_install_failure(self):
        def session(args, op, root=None):
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'data').touch()
            if op == 'start':
                raise ValueError('restart failed')
            return self.info

        with patch.object(app, 'worker', side_effect=session), self.assertRaisesRegex(ValueError, 'restart'):
            app.execute(app.parse(['linux', 'install', '--batch']))
        self.assertTrue(app.recovery_paths(self.home/'libis'/app.LIBIS_VERSION)[1].exists())
        self.assertFalse((self.home/'libis.json').exists())
        self.assertFalse(self.path.exists())

    def test_launch_scripts(self):
        ps = (app.HERE/'windows-msvc.ps1').read_text(encoding='utf-8')
        self.assertIn('windows-msvc @args', ps)
        self.assertIn('exit $LASTEXITCODE', ps)
        shell = shutil.which('sh')
        if not shell or os.name == 'nt':
            return
        # Capture every argument separately without invoking a MATLAB or Python launcher.
        for tool, body in [('python', 'printf "%s\\n" "$@"'), ('python3', 'printf "%s\\n" "$@"'),
                           ('cygpath', 'test "$1" = -am && echo "$2"')]:
            script = self.home/tool
            script.write_text('#!/bin/sh\n'+body+'\n')
            script.chmod(0o700)
        env = dict(os.environ, PATH=str(self.home)+os.pathsep+os.environ['PATH'])
        for script in app.HERE.glob('*.sh'):
            args = ['start', '--dest', str(self.dest), '--gui']
            output = subprocess.check_output([shell, str(script), *args], env=env, text=True)
            self.assertEqual(output.splitlines()[2:], [script.stem, *args])

    def test_shell_help_alias(self):
        for profile in app.profiles():
            for opts in ([], ['ja', 'full']):
                outputs = []
                for action in ('help', '--help'):
                    with patch('sys.stdout', new_callable=io.StringIO) as out:
                        app.main([profile, action, *opts])
                    outputs.append(out.getvalue())
                self.assertEqual(*outputs)
                self.assertIn('help [en|ja] [full]', outputs[0])
                self.assertIn('purge --check --dest PATH', outputs[0])
                self.assertIn('select PATH', outputs[0])
                if 'full' in opts:
                    self.assertEqual(outputs[0].count('  --dest PATH '), 1)
                if profile == 'macos-brew':
                    self.assertIn('./setup/macos-brew.sh select ~/MATLAB-Drive/libis', outputs[0])
                for line in outputs[0].splitlines():
                    self.assertLessEqual(sum(1+(app.unicodedata.east_asian_width(c) in 'FW')
                                             for c in line), 80, line)
        with self.assertRaises(ValueError):
            app.main(['linux', 'help', 'unknown'])

    def test_help_positions(self):
        for args in ['--help', 'linux --help ja', 'linux status --help full', 'status -h en full']:
            with patch('sys.stdout', new_callable=io.StringIO) as out:
                app.main(args.split())
                self.assertIn('--summary', out.getvalue())
        for args in ['oops --help', 'linux typo --help', 'start --dest --help',
                     'status --help en ja', 'status --help full full', '--help -h']:
            with self.assertRaises(ValueError):
                app.main(args.split())
        with redirect_stderr(io.StringIO()):
            for args in ['setup --summary', 'start --summary', 'status --summary --check',
                         'status --summary --summary', 'select --selected']:
                with self.assertRaises(SystemExit):
                    app.parse(['linux', *args.split()])

    def test_single_status_session(self):
        for mode in ('console', 'gui'):
            for options in ([], ['--summary']):
                with patch.object(app, 'environment', return_value={}), \
                        patch.object(app, 'worker', return_value=self.info) as worker:
                    app.main(['linux', 'status', '--fresh', '--'+mode, *options])
                    worker.assert_called_once()
                    self.assertEqual(worker.call_args.args[1], 'status')
                    self.assertTrue(worker.call_args.kwargs['interactive'])
        with patch.object(app, 'worker', return_value=self.info) as worker:
            app.preflight(app.parse(['linux', 'start', '--selected', '--check']))
            worker.assert_called_once()
            self.assertEqual(worker.call_args.args[1], 'start')

    def test_console_report_precedes_wait(self):
        with patch('sys.stdout', new_callable=io.StringIO) as output:
            def ready(cmd, env, cwd):
                self.assertEqual(env['LIBIS_SKIP_STARTUP'], '0')
                request = json.loads(env['LIBIS_REQUEST'])
                self.assertTrue(request['summary'])
                Path(request['result']).write_text(json.dumps(dict(self.info, summary='libis inactive')))
                process = Mock()
                def wait():
                    self.assertEqual(output.getvalue(), 'libis inactive\n')
                    return 0
                process.wait.side_effect = wait
                return process
            args = app.parse(['linux', 'status', '--console', '--summary'])
            args.options = {}
            with patch.object(subprocess, 'Popen', side_effect=ready):
                app.worker(args, 'status', interactive=True)
            with self.assertRaises(ValueError):
                app.print_status(self.info, True)

    def test_gui_summary_has_one_producer(self):
        with patch('sys.stdout', new_callable=io.StringIO) as output:
            app.print_status(dict(self.info, summary='libis inactive'), True, desktop=True)
            self.assertEqual(output.getvalue(), '')
            with self.assertRaises(ValueError):
                app.print_status(self.info, True, desktop=True)
            app.print_status(self.info, False, desktop=True)
            self.assertEqual(json.loads(output.getvalue()), self.info)

    def test_gui_response(self):
        process = Mock()
        process.poll.return_value = 0
        with self.assertRaisesRegex(ValueError, 'timed out'):
            app.await_gui(process, self.path, timeout=0)
        process.poll.return_value = 7
        with self.assertRaisesRegex(ValueError, 'exited with 7'):
            app.await_gui(process, self.path)
        self.path.write_text(json.dumps({'failure': 'activation failed'}))
        with self.assertRaisesRegex(ValueError, 'activation failed'):
            app.await_gui(process, self.path)
        self.path.write_text(json.dumps(self.info))
        app.await_gui(process, self.path)

    def test_auto_release(self):
        with patch.dict(os.environ, LIBIS_MATLAB_STABLE=''):
            for profile in (app.HERE/'profiles').glob('*.json'):
                for action in ('setup','build','update'):
                    args = app.parse([profile.stem, action])
                    with patch.object(app,'launch',return_value={'release':'2026b'}):
                        app.worker(args,'probe')
                    self.assertEqual(args.release,'R2026b')
            args = app.parse(['linux','setup'])
            with patch.object(app,'launch',return_value={}), self.assertRaises(ValueError):
                app.worker(args,'probe')
        with patch.dict(os.environ, LIBIS_MATLAB_STABLE='R2025a'):
            self.assertEqual(app.parse(['linux','setup']).release,'R2025a')
            args = app.parse(['linux','setup','--release','R2026b'])
            with patch.object(app,'launch',return_value={'release':'2025a'}), self.assertRaisesRegex(ValueError, 'does not match'):
                app.worker(args,'probe')
            self.assertEqual(args.release,'R2026b')

    def test_multiple_apps(self):
        args = app.parse(['macos', 'status', '--matlab', 'matlab'])
        apps = [Path('MATLAB_'+r+'.app/bin/matlab') for r in ('R2025a','R2025b')]
        with patch.object(Path, 'glob', return_value=apps), \
             patch.object(app.platform, 'system', return_value='Darwin'), \
             patch.object(app.shutil, 'which', side_effect=lambda s: None if s == 'matlab' else s):
            args.release = ''
            with self.assertRaisesRegex(ValueError, '--matlab'):
                app.environment(args)
            args.release = 'R2025b'
            app.environment(args)
            self.assertIn('R2025b', args.matlab)

    def test_msys(self):
        with patch.object(app.platform, 'system', return_value='Windows'), \
             patch.object(app.platform, 'machine', return_value='AMD64'), \
             patch.object(app.shutil, 'which', side_effect=lambda s: s), \
             patch.dict(os.environ, MSYSTEM='UCRT64', MSYSTEM_PREFIX='/ucrt64'), \
             patch.object(app.subprocess, 'check_output', return_value=str(self.home)) as convert:
            args = app.parse(['build', '--release', 'R2026b'])
            self.assertEqual(args.profile, 'windows-ucrt64')
            self.assertEqual(app.environment(args)['GMP_ROOT'], str(self.home))
            convert.assert_called_with(['cygpath', '-am', '/ucrt64'], text=True)

    def test_dry_and_check(self):
        args = app.parse(['linux', 'start', '--dest', str(self.dest), '--dry-run'])
        self.assertEqual(args.dest, self.dest)
        args = app.parse(['linux', 'setup', '--release', 'R2026b', '--check'])
        with patch.object(app, 'worker', return_value=self.info) as mock:
            app.preflight(args)
            self.assertEqual([c.args[1] for c in mock.call_args_list], ['probe', 'check'])
            self.assertFalse(self.path.exists())

    def test_single_matlab_entry(self):
        self.assertEqual(sorted(p.name for p in app.ROOT.glob('*.m')), ['libis.m'])

    def test_matlab_interfaces(self):
        bridge = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        self.assertTrue(bridge.startswith('function varargout=libis(varargin)'))
        for token in ("start_registered(entry,name,configFile,raw)", "stop_session(s)", "session_status(entry,problem)", "activate_local(name)"):
            self.assertIn(token, bridge)
        self.assertIn("run_command(profile,action,options,inspect,manage);\nif strcmp(action,'build') && ~inspect", bridge)
        self.assertIn("which('libis_activate')", bridge)
        for token in ["setenv('LIBIS_MATLAB_COMMAND',jsonencode(args))", 'onCleanup(',
                      'assert(code==0', 'python3 -B setup/setup.py --from-matlab',
                      'python -B setup/setup.py --from-matlab', "fullfile(matlabroot,'bin','matlab')"]:
            self.assertIn(token, bridge)
        self.assertIn('libis_activate(root,true,source)', bridge)

    def test_setup_inventory(self):
        profiles = {p.stem for p in (app.HERE/'profiles').glob('*.json')}
        wrappers = list(app.HERE.glob('*.sh')) + list(app.HERE.glob('*.ps1'))
        self.assertEqual(len(profiles), 6)
        self.assertCountEqual(profiles, [p.stem for p in wrappers])
        for p in wrappers:
            self.assertIn('setup.py" '+p.stem+' ', p.read_text())
            spec = json.loads((app.HERE/'profiles'/(p.stem+'.json')).read_text())
            self.assertTrue(all(spec.get(k) for k in ('host', 'generator', 'tools')))
            if p.stem in ('windows-clang64', 'windows-ucrt64'):
                self.assertEqual(spec['shell'], p.stem.split('-')[1].upper())
                self.assertIn(spec['compiler'], spec['tools'])
        files = {p.relative_to(app.ROOT).as_posix() for p in app.HERE.rglob('*')
                 if p.suffix in {'.sh', '.ps1', '.json', '.m', '.py'}}
        self.assertEqual(len(files), 23)
        for name in ('matlab-inputs.txt', 'matlab-sources.sha256'):
            lines = (app.ROOT/'cmake/distribution'/name).read_text().splitlines()
            self.assertCountEqual(files, [line.split()[-1] for line in lines if 'setup/' in line and 'test/setup/' not in line])

    def test_management_tools(self):
        tools = ['libis.m', 'libis_shared.m', 'private/libis_manage.m']
        for action in ('install', 'update', 'promote', 'rollback', 'uninstall'):
            name = action+'_libis.m'
            tools.append(name)
            self.assertIn("info=libis_manage('"+action+"',varargin{:});", (app.HERE/name).read_text())
        manager = (app.HERE/'private/libis_manage.m').read_text()
        listing = manager.split("files={'libis.m'", 1)[1].split('};', 1)[0]
        backup = manager.split('function copyTreeTools(src,dst)', 1)[1].split('function copyTree(', 1)[0]
        self.assertCountEqual(['libis_shared.m', 'libis.m'], re.findall("'([^']+[.]m)'", backup))
        self.assertCountEqual(tools, ['libis.m']+re.findall("'([^']+[.]m)'", listing))

    def test_numbered_contract(self):
        shared = (app.HERE/'libis_shared.m').read_text()
        stable, = re.findall(r"^name='([0-9]+[.][0-9]+[.]0)';$", shared, re.M)
        major, minor, _ = stable.split('.')
        draft, = re.findall(r"if strcmp[(]action,'development'[)],result='([^']+)'", shared)
        self.assertRegex(draft, rf'^{major}[.]{int(minor)+1}[.]0-dev[.][1-9][0-9]*$')
        self.assertIn(app.LIBIS_VERSION, (stable, draft))
        for base in (app.ROOT, app.ROOT/'matlab'):
            for doc in ('README.md', 'README.ja.md'):
                self.assertIn('libis/'+app.LIBIS_VERSION, (base/doc).read_text(encoding='utf8'))
        valid = '1.2.3-dev.'+'9'*38
        for name in ('1.0.0', '1.2.3-dev.2', '1.2.3-dev.10', valid):
            self.assertTrue(app.numbered(Path('libis')/name))
        for name in ('01.2.3-dev.1', '1.2.3-dev.0', '1.2.3-dev.01', valid+'1'):
            self.assertFalse(app.numbered(Path('libis')/name))

    def test_unified_actions(self):
        actions = 'select purge start build enable disable copy install setup update status uninstall'.split()
        self.assertCountEqual(app.COMMANDS['actions'], actions)
        self.assertFalse(list((app.HERE/'compat').rglob('*.m')))
        for profile in (app.HERE/'profiles').glob('*.json'):
            for action in actions:
                with self.subTest(profile=profile.stem, action=action):
                    args = app.parse([profile.stem, action, '--dry-run'])
                    self.assertEqual((args.profile, args.action), (profile.stem, action))

    def test_empty_destinations(self):
        entry = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        self.assertIn("args=cellfun(@as_text,varargin,'UniformOutput',false)", entry)
        self.assertIn('assert(~isempty(strtrim(value))', entry)
        self.assertNotIn('varargin(end)=[]', entry)

    def test_update_destinations(self):
        for base, anchor in ((app.ROOT, 'step-7-6'), (app.ROOT/'matlab', 'update-session')):
            for ext in ('.md', '.ja.md'):
                path = base/('README'+ext)
                with self.subTest(page=path):
                    page = path.read_text(encoding='utf-8').split('id="'+anchor+'"', 1)[1]
                    section = page.split('<a id=', 1)[0]
                    blocks = re.findall(r'^```matlab\n(.*?)\n```', section, re.M | re.S)
                    self.assertEqual(len(blocks), 2)
                    for custom, block in enumerate(blocks):
                        lines = block.splitlines()
                        self.assertEqual(len(lines), 1)
                        update = ast.parse(lines[0], mode='eval').body
                        self.assertEqual(update.func.id, 'libis')
                        self.assertEqual([ast.literal_eval(x) for x in update.args[:2]], ['update','macos-brew'])
                        self.assertEqual(len(update.args), 3 + custom)
                        self.assertRegex(ast.literal_eval(update.args[2]), r'^R20\d\d[ab]$')
                        if custom:
                            self.assertEqual(update.args[3].id, 'destination')

    def test_entry_arguments(self):
        source = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        self.assertRegex(source, r"show_help\(\);\s+return")
        self.assertLess(source.index('show_help();'), source.index('parse_arguments('))
        self.assertIn("'setup','profiles','*.json'", source)
        self.assertIn("strcmp([profile '.json'],{profiles(~[profiles.isdir]).name})", source)
        for field in ('modes', 'plans'):
            self.assertIn("strcat('--',spec."+field+"(:))", source)
        for token in ('narginchk(1,1)', 'Duplicate option.', 'Missing option value.', 'absolute_path(args{1})',
                      "profile='auto'", 'Unknown operation', 'Unknown profile', 'Expected release'):
            self.assertIn(token, source)

    def test_worker_contract(self):
        text = (app.HERE/'libis_dispatch.m').read_text(encoding='utf-8')
        cases = re.findall(r'^\s*case (.+)$', text, re.M)
        self.assertEqual(set(re.findall("'([a-z]+)'", ' '.join(cases))),
                         set('probe copy check build start verify disabled status'.split()))
        for token in ["getenv('LIBIS_REQUEST')", 'respond(cfg,info)', 'jsonencode(info)',
                      'rethrow(err)', 'libis_stable(cfg.release)', "make('R2018a',cfg.release,cfg.options)",
                      'libis_install(cfg.destination)', "libis_activate(cfg.root,strcmp(cfg.operation,'start'))",
                      "libis_build_check(cfg.options,'R2018a')"]:
            self.assertIn(token, text)
        activation = (app.HERE/'libis_activate.m').read_text(encoding='utf-8')
        for token in ["libis_setup('local','R2018a')", '[file,~]=libis_setup', 'libis_doctor();',
                      'double(trace(multi([1 2;3 4])))==5']:
            self.assertIn(token, activation)

    def test_activation_error_ids(self):
        source = (app.ROOT/'test/setup/test_activation_paths.m').read_text(encoding='utf-8')
        activation = (app.HERE/'libis_activate.m').read_text(encoding='utf-8')
        self.assertIn("isfile(fullfile(base,'libis_setup.m')),'libis:missingSetup'", activation)
        self.assertIn("strcmp(old.base,base),'libis:shadow'", activation)
        self.assertIn("''libis:testDoctor''", source)
        checks, helper = source.split('function expect_failure(root,expected,activate)')
        self.assertEqual(re.findall(r"^expect_failure\((\w+),'([^']+)'(?:,activate)?\);", checks, re.M),
                         [('missing', 'libis:missingSetup'), ('b', 'libis:shadow'),
                          ('a', 'libis:testDoctor'), ('b', 'libis:testDoctor')])
        self.assertIn("expect_failure(missing,'libis:shadow');", checks)
        self.assertIn("catch err\n    if ~strcmp(err.identifier,expected)\n        rethrow(err);", helper)
        self.assertIn("error('libis:testNoFailure'", helper)

    def test_verifier_inventory_contract(self):
        import runpy
        policy = runpy.run_path(str(app.ROOT/'cmake/distribution/delivery_policy.py'))
        verify = (app.ROOT/'matlab/bin/libis_verify.m').read_text(encoding='utf-8')
        folders = verify.split('for folder=[', 1)[1].split(']', 1)[0]
        samples = verify.split('samples = [', 1)[1].split(']', 1)[0]
        self.assertEqual(set(re.findall(r'"([^"]+)"', folders)), set(policy['RUNTIME_DIRS']))
        self.assertEqual({'samples/matlab/'+n+'.m' for n in re.findall(r'"([^"]+)"', samples)},
                         policy['SAMPLES'])

    def test_early_manifest_failure(self):
        diagnostic = 'test/matlab/test_activation_paths.m: expected matlab/runtime.sha256'
        for action in ('setup', 'build', 'update', 'install', 'copy'):
            for options in ([], ['--check']):
                argv = ['linux', action, '--release', 'R2026b', *options]
                result = subprocess.CompletedProcess([], 1, '', diagnostic)
                with self.subTest(argv=argv), patch.object(app.subprocess, 'run', return_value=result) as run, \
                        patch.object(app, 'environment') as env, patch.object(app, 'worker') as worker, \
                        redirect_stderr(io.StringIO()), self.assertRaises(ValueError) as failure:
                    app.main(argv)
                self.assertIn(diagnostic, str(failure.exception))
                self.assertIn('MATLAB 起動前', str(failure.exception))
                self.assertEqual(run.call_args.args[0][-2:], ['verify', '--build-inputs'])
                env.assert_not_called()
                worker.assert_not_called()
                self.assertFalse(list((self.home/'.libis').glob('*.pending')))

    def test_activation_cleanup(self):
        entry = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        worker = (app.HERE/'libis_dispatch.m').read_text(encoding='utf-8')
        activation = (app.HERE/'libis_activate.m').read_text(encoding='utf-8')
        for text in (entry, worker):
            self.assertIn('onCleanup(@() rmpath(folder))', text)
            self.assertIn("which('libis_activate')", text)
        self.assertLess(entry.index('if ~any(strcmp(strsplit(path,pathsep),folder))'),
                        entry.index('addpath(folder)'))
        self.assertIn('if nargin && temporary', worker)
        self.assertLess(activation.index('previous=path;'), activation.index('addpath(base)'))
        self.assertLess(activation.index('assert(strcmp(old.base,base)'), activation.index('addpath(base)'))
        self.assertLess(activation.index('guard=onCleanup('), activation.index('addpath(base)'))
        self.assertLess(activation.index('Unexpected trace.'), activation.index("remove(state,'pending')"))
        for token in ('path(previous);', 'setappdata(0,key,old)', 'rmappdata(0,key)',
                      "if ~isKey(state,'pending'), return, end"):
            self.assertIn(token, activation)
        for mode in ('batch', 'gui', 'console'):
            args = app.parse(['linux', 'start', '--'+mode])
            args.options = {}
            with patch.object(app.subprocess, 'Popen') as launch, patch.object(app, 'await_gui'):
                launch.return_value.wait.return_value = 0
                if mode == 'batch':
                    with patch.object(app.subprocess, 'run', side_effect=OSError) as launch:
                        with self.assertRaises(OSError):
                            app.launch(args, 'start', app.ROOT, False)
                else:
                    app.launch(args, 'start', app.ROOT, True)
                command = launch.call_args.args[0][-1]
                self.assertIn("strcmp(strsplit(path,pathsep),getenv('LIBIS_WORKER'))", command)
                self.assertIn('libis_dispatch(false)', command)
                self.assertTrue(command.index('addpath(') < command.index('libis_dispatch(true)'))

    def test_documented_commands(self):
        parents = (self.home/'Documents/MATLAB', self.home/'MATLAB-Drive/libis')
        for parent in parents:
            parent.mkdir(parents=True)
        profiles = {p.stem for p in (app.HERE/'profiles').glob('*.json')}
        actions = set('build start copy install status uninstall setup update'.split())
        for base in (app.ROOT, app.ROOT/'matlab'):
            editions = []
            for ext in ('.md', '.ja.md'):
                page = (base/('README'+ext)).read_text(encoding='utf-8')
                self.assertIn(chr(96)+"libis('start',destination)"+chr(96), page)
                management = ["libis('select',folder,'check')", "libis('select',folder)",
                              "libis('purge',destination,'check')", "libis('purge',destination)"]
                self.assertEqual(re.findall(r"^libis[(]'(?:select|purge)'.*[)]$",page,re.M), management)
                page = page.replace('\n'.join(management), '')
                if base == app.ROOT:
                    self.assertIn("libis('update','macos-brew','R2026b',destination)", page)
                    self.assertIn('1コマンド' if ext == '.ja.md' else 'one terminal command', page)
                else:
                    self.assertIn('一部だけ削除' if ext == '.ja.md' else 'Partial removal', page)
                    self.assertIn('ただし ' if ext == '.ja.md' else 'except for ', page)
                if base == app.ROOT:
                    self.assertIn('#initial-recovery)', page)
                    table = page.split('id="step-7-8"', 1)[1].split('id="step-7-9"', 1)[0]
                    self.assertEqual(re.findall(r'^\|(build|copy|install|setup|update|uninstall)\|',
                                                table, re.M),
                                     ['build', 'copy', 'install', 'setup', 'update', 'uninstall'])
                else:
                    recovery = page.split('id="initial-recovery"', 1)[1].split('\n\n**', 2)[1]
                    for token in ('copy', 'install', 'setup', '--release', '--dest', '--check',
                                  '.pending', 'startup-*.bak', 'startup.m'):
                        self.assertIn(token, recovery)
                commands = re.findall(r'(?:[.]\/setup/|[.]\\setup\\)[^\x60\n|]+', page)
                seen = set()
                modes = set()
                options = set()
                for command in commands:
                    script, tail = command.replace('\\', '/').split(' ', 1)
                    self.assertTrue((app.ROOT/script).is_file(), command)
                    profile = Path(script).stem
                    fields = shlex.split(tail.replace('$HOME', self.home.as_posix()))
                    fields = [str(self.home/f[2:]) if f.startswith('~/') else f for f in fields]
                    args = app.parse([profile, *fields])
                    if '--parent' in fields:
                        container = args.parent if args.parent.name == 'libis' else args.parent/'libis'
                        self.assertEqual(args.preview_destination, container/app.LIBIS_VERSION)
                    seen.add((profile, args.action))
                    modes.add(args.mode)
                    options.update(x for x in fields if x.startswith('--'))
                auto = re.findall(r'^python3 -B setup/setup\.py (.*)$', page, re.M)
                if base == app.ROOT:
                    self.assertEqual(auto, ['status'])
                    with patch.object(app, 'detect', return_value='linux') as detect:
                        self.assertEqual(app.parse(shlex.split(auto[0])).action, 'status')
                        detect.assert_called_once()
                    self.assertEqual(modes, {'batch', 'console', 'gui'})
                    self.assertTrue({'--check', '--dry-run', '--verbose'} <= options)
                else:
                    self.assertIn('--dest', options)
                required = {(p, action) for p in profiles for action in actions
                            if base != app.ROOT or p == 'macos-brew' or action == 'setup'}
                required.add(('macos-brew', 'select'))
                self.assertEqual(seen, required)
                matlab = []
                self.assertIn("libis('start',destination)", page)
                if base == app.ROOT:
                    section = page.split('id="step-7-1"', 1)[1].split('id="step-7-6"', 1)[0]
                    matlab = re.findall(r"^libis[(].*[)]$", section, re.M)
                    self.assertEqual(matlab, ["libis('setup','macos-brew')", "libis('setup','macos-brew','overwrite')",
                        "libis('start')", "libis('copy')", "libis('install')"])
                else:
                    self.assertNotIn("fullfile(pwd,'setup','compat')", page)
                    for token in ("libis('start',pwd)", "libis('status','auto')",
                                  "which libis -all", "whos libis"):
                        self.assertIn(token, page)
                    matlab = re.findall(r"^libis[(].*[)]$", page, re.M)
                    session = ["libis('start')", "libis('status')", "libis('stop')"]
                    self.assertEqual(matlab[-4:], session + ["libis('start')"])
                    matlab = matlab[:-4]
                    seen_actions = set()
                    for line in matlab:
                        call = ast.parse(line, mode='eval').body
                        self.assertIsInstance(call, ast.Call)
                        self.assertFalse(call.keywords)
                        action = ast.literal_eval(call.args[0])
                        seen_actions.add(action)
                        args = call.args[1:]
                        if action == 'start':
                            self.assertFalse(args)
                            continue
                        self.assertEqual(ast.literal_eval(args[0]), 'macos-brew')
                        if action == 'setup' and len(args) <= 2:
                            if len(args) == 2:
                                self.assertEqual(ast.literal_eval(args[1]), 'overwrite')
                            continue
                        if action in ('build', 'setup', 'update'):
                            self.assertRegex(ast.literal_eval(args[1]), r'^R20\d\d[ab]$')
                            self.assertEqual(len(args), 2 + int(line.endswith(',destination)')))
                        else:
                            self.assertEqual(len(args), 1 + int('fullfile(' in line or line.endswith(',destination)')))
                    self.assertEqual(seen_actions, actions)
                    self.assertEqual(matlab[-2:], ["libis('update','macos-brew','R2026b')",
                        "libis('update','macos-brew','R2026b',destination)"])
                    for short in ("libis('status')", "libis('build','R2026b')"):
                        self.assertIn(chr(96)+short+chr(96), page)
                editions.append((commands, auto, matlab))
            self.assertEqual(*editions)

    def test_interactive(self):
        for mode in ('console', 'gui'):
            args = app.parse(['linux', 'start', '--'+mode])
            args.options = {}
            with patch.object(app.subprocess, 'run') as run, patch.object(app.subprocess, 'Popen') as gui:
                with patch.object(app, 'await_gui') as ready:
                    gui.return_value.wait.return_value = 0
                    app.worker(args, 'start', interactive=True)
                    ready.assert_called_once()
                    self.assertEqual(gui.return_value.wait.called, mode == 'console')
                call = gui
                call.assert_called_once()
                command = call.call_args.args[0]
                self.assertEqual('-nodesktop' in command, mode == 'console')
                self.assertIn('-r', command)
                self.assertNotIn('-batch', command)


if __name__ == '__main__':
    unittest.main()

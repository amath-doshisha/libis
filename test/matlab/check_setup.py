# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise setup without running MATLAB or touching personal startup files."""
from contextlib import redirect_stderr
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

    def test_conflicts(self):
        for changes in (dict(userpath=''), dict(userpath=os.pathsep.join([str(self.home)]*2)),
                        dict(startups=[str(self.dest)])):
            with self.assertRaises(ValueError):
                app.startup(dict(self.info, **changes))
        self.path.with_suffix('.p').touch()
        with self.assertRaises(ValueError):
            app.startup(self.info)

    def test_restore(self):
        with patch.object(app, 'worker', side_effect=ValueError('failed')):
            for original in (None, b'% custom\n'):
                if original:
                    self.path.write_bytes(original)
                with self.assertRaisesRegex(ValueError, 'failed'):
                    app.configure(None, self.info, self.dest)
                self.assertEqual(self.path.read_bytes() if self.path.exists() else None, original)

    def test_changed(self):
        self.path.write_bytes(b'newer')
        with self.assertRaises(ValueError):
            app.replace(self.path, b'old', b'overwrite')
        self.assertEqual(self.path.read_bytes(), b'newer')

    def test_args(self):
        with redirect_stderr(io.StringIO()), patch.dict(os.environ, LIBIS_MATLAB_STABLE=''):
            for args in ('build', 'setup --release latest', 'copy --dest relative',
                         'start --batch --gui', 'disable --dest relative'):
                with self.assertRaises(SystemExit):
                    app.parse(['linux']+args.split())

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
            app.configure(None, self.info, self.dest)
            app.configure(None, self.info, self.dest)
            app.configure(None, self.info, None)
            self.assertFalse(self.path.exists())
            for original in (b'', b'% custom', b'\xef\xbb\xbf% line\r\n% no newline'):
                self.path.write_bytes(original)
                if os.name != 'nt':
                    self.path.chmod(0o640)
                app.configure(None, self.info, self.dest)
                app.configure(None, self.info, None)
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

    def test_partial_removal(self):
        record = self.make_copy()
        with patch.object(Path, 'unlink', side_effect=PermissionError()), self.assertRaises(PermissionError):
            app.remove_copy(self.dest)
        self.assertTrue(record.exists())
        self.assertEqual(next(self.home.glob('.libis-remove-*/runtime/file')).read_bytes(), b'old')

    def test_update(self):
        record = self.make_copy()
        args = app.parse(['linux', 'update', '--dest', str(self.dest), '--release', 'R2026b'])

        def session(args, op, root=None):
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'file').write_bytes(b'new')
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
                     startup=app.startup_snapshot(self.info, self.dest),
                     files=app.inventory(self.dest), backup=None)
        for phase in ('registered', 'verified'):
            data = json.dumps(dict(state, phase=phase)).encode()
            pending.write_bytes(data)
            with patch.object(app, 'worker') as worker, self.assertRaisesRegex(ValueError, 'Startup changed'):
                app.copy_runtime(args, self.info)
            worker.assert_not_called()
            self.assertFalse(self.path.exists())
            self.assertEqual(pending.read_bytes(), data)

    def test_invalid_install_records(self):
        record = self.make_copy()
        pending = record.with_suffix('.pending')
        args = app.parse(['linux', 'install', '--dest', str(self.dest)])
        self.path.write_bytes(b'% personal')
        settings = app.startup_snapshot(self.info, self.dest)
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
        settings = app.startup_snapshot(self.info, self.dest)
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
        backup.write_bytes(b'% original')
        with patch.object(app, 'worker') as worker:
            app.copy_runtime(args, self.info)
            worker.assert_called_once_with(args, 'verify', self.dest)
        self.assertFalse(pending.exists())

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
    if operation == 'verify' and stop == 'after_verify':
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
                             ('install','registering'), ('install','receipt'), ('install','.m'), ('install','after_verify'),
                             ('setup','building'), ('setup','registered'), ('setup','verified')]:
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
                self.assertEqual(state['operation'], action)
                if stop in ('.m', 'registered', 'after_verify', 'verified'):
                    self.assertEqual(Path(state['backup']).read_bytes(), b'% personal')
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
                    if stop in ('registered', 'verified', 'after_verify'):
                        registered = path.read_bytes()
                        path.write_bytes(b'% personal')
                        with patch.object(app, 'configure') as configure, self.assertRaisesRegex(
                                ValueError, 'Startup changed'):
                            app.execute(args)
                        configure.assert_not_called()
                        self.assertEqual(path.read_bytes(), b'% personal')
                        self.assertEqual(pending.read_bytes(), saved)
                        path.write_bytes(registered)
                    if stop in ('registered', 'receipt', 'copied', 'after_verify'):
                        target = {'registered': path, 'receipt': record, 'copied': dest/'data',
                                  'after_verify': path}[stop]
                        original = target.read_bytes()
                        target.write_bytes(original+b'% edit')
                        with self.assertRaises(ValueError):
                            app.execute(args)
                        self.assertEqual(target.read_bytes(), original+b'% edit')
                        self.assertTrue(pending.exists())
                        target.write_bytes(original)
                    app.execute(args)
                    self.assertFalse(pending.exists())
                    self.assertEqual(calls[-1], 'start' if action == 'copy' else 'verify')
                    self.assertEqual(calls.count('copy'), int(stop == 'building'))
                    app.checked_copy(dest)

    def test_permission_parity(self):
        self.path.write_bytes(b'% keep')
        with patch.object(app, 'startup_attributes', side_effect=ValueError('ACL')), \
                patch.object(app, 'worker', return_value=self.info):
            args = app.parse(['linux', 'disable'])
            for check in (app.preflight, app.execute):
                with self.assertRaisesRegex(ValueError, 'ACL'):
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
            elif op == 'verify':
                self.assertEqual(env['LIBIS_SKIP_STARTUP'], '0')
                self.assertIn(app.BEGIN, self.path.read_text(encoding='utf-8'))
                self.assertEqual(cfg['root'], str(self.dest))
            Path(cfg['result']).write_text(json.dumps(self.info))

        with patch.object(app.subprocess, 'run', side_effect=session):
            for action, expected in [
                ('setup', ['probe', 'build', 'copy', 'verify']),
                ('enable', ['start', 'verify']),
                ('disable', ['probe', 'disabled']),
                ('uninstall', ['status']),
                ('build', ['build', 'start']),
                ('start', ['start']),
                ('copy', ['probe', 'copy', 'start']),
                ('uninstall', ['status']),
                ('install', ['probe', 'copy', 'verify'])]:
                calls.clear()
                extra = [] if action in ('disable', 'build', 'start') else ['--dest', str(self.dest)]
                args = app.parse(['linux', action, '--release', 'R2026b']+extra)
                args.options = {}
                app.execute(args)
                self.assertEqual(calls, expected)

    def test_resumed_registration_rollback(self):
        for action in ('install', 'setup'):
            for stop in ('normal', 'before_restore', 'after_restore', 'manual'):
                for original in (None, b'% personal'):
                    with self.subTest(action=action, stop=stop, original=original):
                        self.retry_registration(action, stop, original)

    def retry_registration(self, action, stop, original):
        home = Path(tempfile.mkdtemp(dir=self.home))
        path, dest = home/'startup.m', home/'copy'
        if original is not None:
            path.write_bytes(original)
        info = dict(self.info, userpath=str(home))
        pending = app.receipt(dest).with_suffix('.pending')
        calls = []
        def worker(args, op, root=None):
            calls.append(op)
            if op == 'copy':
                dest.mkdir()
                (dest/'data').write_bytes(b'original')
            if op == 'verify' and calls.count(op) == 1:
                if stop == 'manual':
                    if original is None:
                        path.unlink()
                    else:
                        path.write_bytes(original)
                raise ValueError('verification failed')
            return info

        save = app.replace
        def interrupt(target, before, data):
            if target == pending:
                phase = json.loads(data)['phase']
                if phase == 'receipt' and 'verify' in calls and stop == 'after_restore':
                    raise InterruptedError
            save(target, before, data)
            if target == pending and ((phase == 'receipt' and 'verify' not in calls) or
                    (phase == 'registering' and 'verify' in calls and stop == 'before_restore')):
                raise InterruptedError

        def run():
            app.execute(app.parse(['linux', action, '--release', 'R2026b', '--dest', str(dest)]))

        with patch.object(app, 'worker', side_effect=worker):
            with patch.object(app, 'replace', side_effect=interrupt):
                with self.assertRaises(InterruptedError):
                    run()
                with self.assertRaises((ValueError, InterruptedError)):
                    run()
            phase = json.loads(pending.read_bytes())['phase']
            if stop == 'manual':
                self.assertEqual(phase, 'registered')
                with self.assertRaisesRegex(ValueError, 'Startup changed'):
                    run()
                self.assertEqual(path.read_bytes() if path.exists() else None, original)
                return
            self.assertEqual(phase, 'receipt' if stop == 'normal' else 'registering')
            if stop != 'before_restore':
                self.assertEqual(path.read_bytes() if path.exists() else None, original)
            run()
            self.assertFalse(pending.exists())
            self.assertEqual(calls.count('verify'), 2)
            self.assertEqual(calls.count('copy'), 1)
            self.assertEqual(calls.count('build'), int(action == 'setup'))
            self.assertEqual(path.read_bytes(), app.edit(original or b'', dest, original is None))

    def test_install_failure(self):
        def session(args, op, root=None):
            if op == 'copy':
                args.dest.mkdir()
                (args.dest/'data').touch()
            if op == 'verify':
                raise ValueError('restart failed')
            return self.info

        with patch.object(app, 'worker', side_effect=session), self.assertRaisesRegex(ValueError, 'restart'):
            app.execute(app.parse(['linux', 'install']))
        self.assertFalse((self.home/'libis').exists())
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
        self.assertTrue(bridge.startswith('function libis(varargin)'))
        self.assertIn("if strcmp(action,'start')\n    activate_local(destination);\n    return", bridge)
        self.assertIn("run_command(profile,action,release,destination);\nif strcmp(action,'build')", bridge)
        self.assertIn("which('libis_activate')", bridge)
        for token in ["setenv('LIBIS_MATLAB_COMMAND',jsonencode(args))", 'onCleanup(',
                      'assert(code==0', 'python3 -B setup/setup.py --from-matlab',
                      'python -B setup/setup.py --from-matlab', "fullfile(matlabroot,'bin','matlab')"]:
            self.assertIn(token, bridge)
        self.assertIn('libis_activate(root,true)', bridge)

    def test_compatibility_wrappers(self):
        folder = app.HERE/'compat'
        names = 'start build enable disable copy install_user setup_user update status uninstall'.split()
        self.assertEqual({f.stem for f in folder.glob('*.m')}, {'libis_'+name for name in names})
        for name in names:
            source = (folder/('libis_'+name+'.m')).read_text(encoding='utf-8')
            self.assertTrue(source.startswith('function libis_'+name+'(varargin)'))
            self.assertIn("which('libis')", source)
            action = name.removesuffix('_user')
            self.assertIn("libis('"+action+"',varargin{:});", source)
            self.assertNotIn('system(', source)

    def test_empty_destinations(self):
        # Check the source contract without invoking a real installation.
        positions = dict(copy=2, enable=2, install_user=2, uninstall=2, setup_user=3, update=3)
        for name in (*positions, 'start', 'build', 'status', 'disable'):
            text = (app.HERE/'compat'/('libis_'+name+'.m')).read_text(encoding='utf-8')
            with self.subTest(wrapper=name):
                if name not in positions:
                    self.assertNotIn('varargin(end)=[]', text)
                    continue
                guard = ("if nargin==%d && ((ischar(varargin{end}) && isequal(varargin{end},'')) || ...\n"
                         '        (isstring(varargin{end}) && isequal(varargin{end},"")))\n'
                         '    varargin(end)=[];\nend\nlibis(')
                self.assertIn(guard % positions[name], text)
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
                        self.assertEqual(len(lines), 3)
                        self.assertEqual(lines[0], "libis('disable','macos-brew')")
                        update, enable = (ast.parse(line, mode='eval').body for line in lines[1:])
                        for call, action in ((update, 'update'), (enable, 'enable')):
                            self.assertEqual(call.func.id, 'libis')
                            self.assertFalse(call.keywords)
                            self.assertEqual([ast.literal_eval(x) for x in call.args[:2]],
                                             [action, 'macos-brew'])
                        self.assertEqual(len(update.args), 3 + custom)
                        self.assertRegex(ast.literal_eval(update.args[2]), r'^R20\d\d[ab]$')
                        self.assertEqual(len(enable.args), 3)
                        if custom:
                            self.assertEqual(update.args[3].id, 'destination')
                            self.assertEqual(enable.args[2].id, update.args[3].id)
                        else:
                            self.assertEqual(ast.unparse(enable.args[2]), "fullfile(userpath, 'libis')")
                    terms = (('`update` の第4引数', '`enable` の第3引数') if ext == '.ja.md'
                             else ('fourth argument of `update`', 'third argument of `enable`'))
                    for term in terms:
                        self.assertIn(term, section)

    def test_entry_arguments(self):
        source = (app.ROOT/'libis.m').read_text(encoding='utf-8')
        self.assertIn("show_help();\n    return", source)
        self.assertLess(source.index('show_help();'), source.index('parse_arguments('))
        for profile in (app.HERE/'profiles').glob('*.json'):
            self.assertIn("'"+profile.stem+"'", source)
        for token in ('narginchk(1,2)', 'narginchk(2,4-', 'narginchk(1,3-', 'target.isAbsolute()',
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
        for token in ["libis_setup('local','R2018a')", 'file=libis_check()', 'libis_doctor\n',
                      'double(trace(multi([1 2;3 4])))==5']:
            self.assertIn(token, activation)

    def test_activation_error_ids(self):
        source = (app.ROOT/'test/setup/test_activation_paths.m').read_text(encoding='utf-8')
        activation = (app.HERE/'libis_activate.m').read_text(encoding='utf-8')
        self.assertIn("isfile(fullfile(base,'libis_setup.m')),'libis:missingSetup'", activation)
        self.assertIn("strcmp(old.base,base),'libis:shadow'", activation)
        self.assertIn("''libis:testDoctor''", source)
        checks, helper = source.split('function expect_failure(root,expected)')
        self.assertEqual(re.findall(r"^expect_failure\((\w+),'([^']+)'\);", checks, re.M),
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
        profiles = {p.stem for p in (app.HERE/'profiles').glob('*.json')}
        actions = set('build start enable copy install disable status uninstall setup update'.split())
        for base in (app.ROOT, app.ROOT/'matlab'):
            editions = []
            for ext in ('.md', '.ja.md'):
                page = (base/('README'+ext)).read_text(encoding='utf-8')
                self.assertIn(chr(96)+"libis('start',destination)"+chr(96), page)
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
                    args = app.parse([profile, *fields])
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
                self.assertEqual(seen, required)
                matlab = []
                self.assertIn("libis('start',destination)", page)
                if base == app.ROOT:
                    section = page.split('id="step-7-1"', 1)[1].split('id="step-7-6"', 1)[0]
                    matlab = re.findall(r"^libis[(].*[)]$", section, re.M)
                    self.assertEqual(matlab, ["libis('setup','macos-brew','R2026b')",
                        "libis('start')", "libis('enable')", "libis('copy')", "libis('install')"])
                else:
                    for token in ("addpath(fullfile(pwd,'setup','compat'))",
                                  "rmpath(fullfile(pwd,'setup','compat'))",
                                  "which libis -all", "whos libis"):
                        self.assertIn(token, page)
                    matlab = re.findall(r"^libis[(].*[)]$", page, re.M)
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
                        if action in ('build', 'setup', 'update'):
                            self.assertRegex(ast.literal_eval(args[1]), r'^R20\d\d[ab]$')
                            self.assertEqual(len(args), 2 + int(line.endswith(',destination)')))
                        else:
                            self.assertEqual(len(args), 1 + int('fullfile(' in line or line.endswith(',destination)')))
                    self.assertEqual(seen_actions, actions)
                    self.assertEqual(matlab[-6:-3], ["libis('disable','macos-brew')",
                        "libis('update','macos-brew','R2026b')",
                        "libis('enable','macos-brew',fullfile(userpath,'libis'))"])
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

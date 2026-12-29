# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Isolated development registry tests. All archives in these fixtures are inert."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'cmake/distribution'))
import register_static as reg
import candidate as c


class Registry(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = root = Path(tmp.name)
        self.lib = lib = root/'lib'
        self.target = t = 'linux/aarch64/clang'
        self.binary = lib/t/'libis.a'
        self.other = 'windows/x64/msvc'
        for name in ('src/a.c','include/a.h','CMakeLists.txt','cmake/distribution/Toolchain.cmake',
                     'lib/README.md','lib/README.ja.md','lib/legacy.mk','lib/'+t+'/libis.a'):
            path = root/name
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(name.encode())
        (root/'cmake/distribution/targets.txt').write_text(t+'\n'+self.other+'\n')
        c.write(root/c.META,dict(source='HEAD'))
        self.template = root/'kit.zip'
        with ZipFile(self.template,'w') as z:
            z.write(self.binary,'lib/libis.a')
        self.row = dict(target=t,compiler='Clang 18',source='a'*40,GMP='6.3.0',MPFR='4.2.1')
        self.item = dict(self.row,**reg.inputs(root),binary_sha256=c.digest(self.binary),
                         inventory='b'*64,logs={})
        self.row.update(status='passed',tests=reg.COUNTS,configuration='Release static',
                        bundled_dependencies=[],archive='lib/libis.a',sha256=c.digest(self.binary),
                        archive_sha256=c.digest(self.binary),zip_sha256=c.digest(self.template))
        self.report = dict(inventory='b'*64,builds={t:self.row},failed=[],checks={},
                           zip_roundtrip='passed',publication='HOLD',
                           delivery=dict.fromkeys(['inventory','documents','zip','local_clone'],'passed'))
        routes = {k:dict(status='passed',direct='passed',archive_sha256=self.row['sha256'])
                  for k in ('I','II','III')}
        for key in reg.transport_keys(t):
            origin, label = key.split('|')
            log = root/key.replace('|','-').replace(':','-').replace('/','-')
            result = dict(status='passed',exit=0,log=log.name)
            text = 'TRANSPORT '+origin+'\nINVENTORY '+self.report['inventory']+'\n'
            if label.startswith('C:'):
                result['details'] = dict(target=t,detected=t,routes=routes)
                text += 'ROUTES '+json.dumps(result['details'])
            else:
                text += f'README PLATFORM {t}\nROLLBACK PASS {t}\ndifference = 1\nREADME PASS {t}'
            log.write_bytes(text.encode())
            result['sha256'] = self.item['logs'][key] = c.digest(log)
            self.report['checks'][key] = result
        c.write(lib/'TESTS.json',dict(targets={t:self.row}))
        (lib/'SHA256SUMS').write_bytes(reg.checksums({t:self.item}))
        c.write(lib/'MASTER.json',dict(schema=reg.SCHEMA,targets={t:self.item},
                                     records_sha256=reg.hashed({t:self.item}),
                                     tests_sha256=c.digest(lib/'TESTS.json')))

    def evidence(self):
        return reg.verify_trials(self.root,self.report,self.target,self.row,'b'*64)

    def test_register(self):
        self.assertEqual(self.evidence(), self.item['logs'])
        with patch.object(reg,'ROOT',self.root), patch.object(c,'git',return_value=b''), \
                patch.object(reg,'accepted',return_value=(self.item,self.row,self.binary)):
            reg.register(self.root,[(self.target,self.root)])
        self.assertEqual(reg.available(self.root),{self.target:self.binary})

    def test_unexecuted(self):
        self.report['checks']['clone|README:'+self.target]['status']='not_run'
        with self.assertRaises(ValueError):
            self.evidence()

    def test_failed(self):
        self.report['failed']=['zip|C:'+self.target]
        with self.assertRaises(ValueError):
            self.evidence()

    def test_abi(self):
        self.report['checks']['zip|C:'+self.target]['details']['detected']=self.other
        with self.assertRaises(ValueError):
            self.evidence()

    def test_binary(self):
        self.binary.write_bytes(b'wrong')
        with self.assertRaises(ValueError):
            reg.available(self.root)

    def stale(self,name):
        (self.root/name).write_bytes(b'changed')
        self.assertEqual(reg.inspect(self.root)[0][self.target],'STALE')
        self.assertFalse(reg.available(self.root))

    def test_headers(self):
        self.stale('include/a.h')

    def test_source(self):
        self.stale('src/a.c')

    def test_settings(self):
        self.stale('cmake/distribution/Toolchain.cmake')

    def test_document_rules(self):
        path = self.root/'CMakeLists.txt'
        current, old = reg.DOCUMENT_RULES[path.name][0]
        path.write_bytes(old)
        expected = reg.inputs(self.root)
        path.write_bytes(current)
        self.assertEqual(expected, reg.inputs(self.root, previous_docs=True))
        path.write_bytes(current + b'add_compile_definitions(CHANGED)\n')
        self.assertNotEqual(expected, reg.inputs(self.root, previous_docs=True))

    def test_document(self):
        (self.lib/'README.md').write_text('new guide')
        self.assertIn(self.target,reg.available(self.root))

    def test_rollback(self):
        with self.assertRaises(OSError):
            reg.replace(self.lib,self.root/'absent',self.root/'backup')
        self.assertIn(self.target,reg.available(self.root))

    def test_publish_in_place(self):
        import shutil
        inode = self.binary.stat().st_ino
        with reg.transaction(self.root) as stage:
            shutil.copytree(self.lib, stage)
            (stage/'README.md').write_text('updated')
        self.assertEqual(self.binary.stat().st_ino, inode)
        self.assertEqual((self.lib/'README.md').read_text(), 'updated')

    def test_publish_failure(self):
        import shutil
        original = reg.snapshot(self.lib)
        for exc in (OSError, KeyboardInterrupt):
            with self.assertRaises(exc), patch.object(reg, 'put', side_effect=exc):
                with reg.transaction(self.root) as stage:
                    shutil.copytree(self.lib, stage)
                    (stage/'README.md').write_text('updated')
            self.assertEqual(reg.snapshot(self.lib), original)

    def test_loss_after_write(self):
        import shutil
        original = reg.snapshot(self.lib)
        put = reg.put
        def lose(src, dest):
            put(src, dest)
            if src.parent.name == 'lib':
                shutil.rmtree(self.lib)
        with self.assertRaises(ValueError), patch.object(reg, 'put', lose):
            with reg.transaction(self.root) as stage:
                shutil.copytree(self.lib, stage)
                (stage/'README.md').write_text('updated')
        self.assertEqual(reg.snapshot(self.lib), original)

    def test_interrupted_backup(self):
        import shutil
        backup = self.root/'.libis-static-previous'
        shutil.copytree(self.lib, backup)
        with self.assertRaises(ValueError), reg.transaction(self.root):
            self.fail('must preserve previous state')
        self.assertEqual(reg.snapshot(backup), reg.snapshot(self.lib))

    def test_busy(self):
        with reg.transaction(self.root) as stage:
            with self.assertRaises(FileExistsError), reg.transaction(self.root):
                self.fail('concurrent transaction')
            import shutil
            shutil.copytree(self.lib,stage)
        self.assertIn(self.target,reg.available(self.root))

    def test_missing_target(self):
        self.assertEqual(reg.inspect(self.root)[0][self.other],'MISSING')

    def test_foreign_files(self):
        for name in ('private.txt','libis.a','libis.lib','old.zip','multi_mex.mexw64'):
            p = self.lib/name
            p.touch()
            with self.assertRaises(ValueError):
                reg.available(self.root)
            p.unlink()

    def test_zip(self):
        dest = self.root/'out'
        dest.mkdir()
        rec = {self.target:(self.row,None,self.template)}
        _, binary, archive = reg.repack(self.root,rec,dest)[self.target]
        self.assertEqual(binary,self.binary)
        self.assertEqual(archive.read_bytes(),self.template.read_bytes())

    def test_corrupt_ledger(self):
        for name in reg.LEDGERS:
            path = self.lib/name
            original = path.read_bytes()
            path.write_bytes(b'bad')
            with self.assertRaises(ValueError):
                reg.inspect(self.root)
            path.write_bytes(original)

    def test_wrong_trial(self):
        self.report['inventory']='a'*64
        with self.assertRaises(ValueError):
            self.evidence()


if __name__=='__main__':
    unittest.main()

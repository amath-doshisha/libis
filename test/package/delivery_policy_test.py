# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise the source-only delivery policy with synthetic files, without Git or MATLAB."""
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'cmake/distribution'))
import handoff
from delivery_policy import check_data, check_name, matlab_source_only
from master import verify_delivery


class Policy(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.put('matlab/runtime.sha256', b'')
        self.put('cmake/distribution/matlab-sources.sha256', b'')

    def put(self, name, data):
        path = self.root/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def test_private_review(self):
        for name in ('contract-review.md','source-provenance.tsv','source-review.md',
                     'release-decision.md','review-status.json'):
            with self.assertRaisesRegex(ValueError, 'MATLAB source only'):
                check_name('doc/'+name.upper())
        with self.assertRaisesRegex(ValueError,'private review record'):
            check_data('doc/notes.txt', b'LIBIS_PRIVATE_' + b'REVIEW_V1')

    def test_names(self):
        for name in ('SDK/mexAdapter.hpp', 'include/MatlabDataArray.hpp', 'bin/libmx.so.1',
                     'doc/NETWORK.LIC', 'runtime/libmwmclmcrrt.dylib', 'old/a.mexw64',
                     'test/.env.local', 'test/old.ctf', 'matlab/bin/copy.dll', 'private/note.md'):
            with self.subTest(name=name), self.assertRaises(ValueError):
                check_name(name)

    def test_renamed(self):
        for raw in (b'MZ'+bytes(128), b'\x7fELF', b'\xcf\xfa\xed\xfe', b'PK\x03\x04',
                    b'!<arch>\n', b'void '+b'mexfilerequiredapiversion(void);',
                    b'Copyright (c) 2001 '+b'The Math'+b'Works, Inc.',
                    b'#ifndef '+b'MATRIX_H', b'INCREMENT '+b'MATLAB MLM example'):
            with self.subTest(kind=raw[:4]), self.assertRaises(ValueError):
                check_data('copy.txt', raw)
        check_data('gateway.c', b'#include "mex.h"\nvoid mexFunction(void);')
        with self.assertRaises(ValueError):
            check_data('libis.a', b'!<arch>\n'+b'mexFunction', archive=True)

    def test_local_data(self):
        marker = b'fictional-value'
        for prefix in (b'/Users/', b'/home/', b'C:/Users/', b'C:\\Users\\',
                       b'api_key'+b'=', b'"password"'+b': "', b'MLM_LICENSE_FILE'+b'='):
            with self.subTest(prefix=prefix), self.assertRaises(ValueError) as failure:
                check_data('example.txt', prefix+marker+b'/example')
            self.assertNotIn(marker.decode(), str(failure.exception))

    def test_inventory(self):
        name = 'matlab/c/example.c'
        original = b'/* sample */\n'
        self.put('cmake/distribution/matlab-sources.sha256',
                 (sha256(original).hexdigest()+'  '+name+'\n').encode())
        self.put(name, original.replace(b'\n', b'\r\n'))
        matlab_source_only([name], self.root)
        for names in ([], [name,'matlab/new.m'], [name]):
            self.put('matlab/new.m', b'new')
            if names == [name]:
                self.put(name, b'changed')
            with self.subTest(names=names), self.assertRaises(ValueError):
                matlab_source_only(names, self.root)

    def test_c_zip(self):
        name = 'lib/dist/libis-test.zip'
        target = self.put(name, b'')
        for member, data in (('lib/libis.a', b'!<arch>\n'), ('doc/copy.md', b'MZ'+bytes(32)),
                             ('include/mex.h', b'test'), ('doc/inner.zip', b'other')):
            with ZipFile(target, 'w') as z:
                z.writestr(member, data)
            if member == 'lib/libis.a':
                matlab_source_only([name], self.root)
            else:
                with self.subTest(member=member), self.assertRaises(ValueError):
                    matlab_source_only([name], self.root)

    def test_recomputed_delivery(self):
        self.put('doc/old.md', b'\x7fELF')
        record = dict(schema=1, source='a'*40, files=handoff.files(self.root))
        self.put('DELIVERY.json', json.dumps(record).encode())
        with self.assertRaisesRegex(ValueError, 'unexpected binary'):
            verify_delivery(self.root, dict(source=record['source'], phase='candidate', mex={}))

    def test_hidden_zip_member(self):
        for name in ('.git/config','.DS_Store','./other','private/record'):
            path=self.root/'copy.zip'
            with ZipFile(path,'w') as z:
                z.writestr('libis-master/'+name,b'fixture')
            with self.assertRaises(ValueError):
                handoff.extract(path,self.root/'out')

    @unittest.skipUnless(shutil.which('git'), 'requires Git')
    def test_missing_historical_manifest(self):
        def git(*args):
            return subprocess.check_output(['git', *args], cwd=self.root).decode().strip()
        git('init', '-q')
        git('add', 'matlab/runtime.sha256')
        git('-c', 'user.name=Test', '-c', 'user.email=test@localhost', 'commit', '-qm', 'old')
        old = git('rev-parse', 'HEAD')
        git('add', '.')
        git('-c', 'user.name=Test', '-c', 'user.email=test@localhost', 'commit', '-qm', 'current')
        with self.assertRaisesRegex(ValueError, old + r'.*matlab-sources\.sha256'):
            handoff.history(self.root, 'HEAD')

    def test_deleted_file_in_history(self):
        def git(*args):
            subprocess.run(['git','-c','user.name=Test','-c','user.email=test@localhost',
                            '-c','commit.gpgsign=false',*args],cwd=self.root,check=True)
        git('init','-q')
        git('add','.')
        git('commit','-qm','clean')
        self.assertEqual(handoff.history(self.root,'HEAD'),1)
        hidden=self.put('old.txt',b'MZ'+bytes(40))
        git('add','old.txt')
        git('commit','-qm','old binary')
        hidden.unlink()
        git('commit','-qam','remove')
        with self.assertRaisesRegex(ValueError,'unexpected binary'):
            handoff.history(self.root,'HEAD')

    def test_failed_handoff_leaves_no_output(self):
        out = self.root/'result'
        def fake_git(root, *args):
            if args[0] == 'remote':
                return handoff.REMOTE
            if args[0] == 'archive':
                with ZipFile(args[-2], 'w') as z:
                    for name in handoff.files(root):
                        z.write(root/name,'libis-master/'+name)
            return 'copy.md'
        self.put('copy.md', b'\x7fELF')
        with patch.object(handoff,'history',return_value=1), patch.object(handoff,'ROOT',self.root), patch.object(handoff,'git',fake_git), \
                patch.object(handoff,'master_commit',return_value='a'*40):
            with self.assertRaisesRegex(ValueError, 'unexpected binary'):
                handoff.prepare(out, True)
        self.assertFalse(out.exists())


if __name__ == '__main__':
    unittest.main()

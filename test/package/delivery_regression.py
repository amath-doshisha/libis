# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Offline selection, receipt and status checks. No build or publication."""
from pathlib import Path
import argparse
import io
import os
from zipfile import ZipFile
import json
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import acceptance as a
import candidate as c
from handoff import receipt, prepare
from master import matlab_source_only


class SourcePolicy(unittest.TestCase):
    def test_drive_build_inputs(self):
        from master import ignored_entry
        with tempfile.TemporaryDirectory() as tmp:
            marker = Path(tmp)/'.MATLABDriveTag'
            marker.mkdir()
            self.assertFalse(ignored_entry(marker))
            marker.rmdir()
            marker.write_bytes(b'x'*36)
            self.assertFalse(ignored_entry(marker))
            marker.write_bytes(b'11111111-1111-4111-8111-111111111111')
            self.assertTrue(ignored_entry(marker))
            self.assertFalse(ignored_entry(marker.with_suffix('.bak')))

    def test_setup_helper_scope(self):
        from handoff import extract, files
        helper = 'setup/private/libis_manage.m'
        matlab_source_only([helper])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'source.zip'
            with ZipFile(path, 'w') as z:
                z.writestr('libis-master/setup/private/', '')
                z.writestr('libis-master/'+helper, 'helper')
            tree = extract(path, Path(tmp)/'source')
            self.assertEqual(set(files(tree)), {helper})
            for bad in ('private/libis_manage.m', 'setup/private/other.m',
                        'setup/compat/private/libis_compat_args.m', 'setup/compat/libis_start.m',
                        'setup/private/ChatGPT/file.m', helper.upper()):
                with self.assertRaises(ValueError):
                    matlab_source_only([bad])
                with ZipFile(path, 'w') as z:
                    z.writestr('libis-master/'+bad, 'unexpected')
                with self.assertRaises(ValueError):
                    extract(path, Path(tmp)/'bad')
            (tree/helper).with_name('other.m').write_text('unexpected')
            with self.assertRaises(ValueError):
                files(tree)

    def test_gateway_helper_scope(self):
        from handoff import extract, files
        folder = 'matlab/tools/private/'
        helpers = {folder+'libis_gateway_paths.m', folder+'libis_compiler_id.m'}
        matlab_source_only(helpers)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'source.zip'
            with ZipFile(path, 'w') as z:
                z.writestr('libis-master/'+folder, '')
                for helper in helpers:
                    z.writestr('libis-master/'+helper, 'helper')
            self.assertEqual(set(files(extract(path, Path(tmp)/'source'))), helpers)
            for bad in (folder+'other.m', folder+'LIBIS_COMPILER_ID.m', 'private/libis_gateway_paths.m'):
                with self.assertRaises(ValueError):
                    matlab_source_only([bad])
                with ZipFile(path, 'w') as z:
                    z.writestr('libis-master/'+bad, 'unexpected')
                with self.assertRaises(ValueError):
                    extract(path, Path(tmp)/'bad')

    def test_unavailable_source(self):
        with patch.object(c, 'git', side_effect=subprocess.CalledProcessError(1, 'git')):
            with self.assertRaisesRegex(ValueError, 'original development repository'):
                c.selection(dict(source='a'*40, c=[], mex={}, stable=None))

    def test_static_review_binding(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            kit=root/'kit.zip'
            kit.write_bytes(b'test')
            binary=root/'libis.a'
            binary.write_bytes(b'current')
            row=dict(redistribution='hold',bundled_dependencies=[],source='rev',
                     status='passed',license_manifest_sha256='license')
            plan=dict(phase='release',source='rev')
            records={'target':(row,binary,kit)}
            item=dict(binary=c.digest(binary),kit=c.digest(kit),license='license')
            review=dict(source='rev',scope='C static only',publication='HOLD',
                        decision='reviewed',targets={'target':item})
            path=root/'static-review.json'
            with self.assertRaisesRegex(ValueError, 'SELECTION.md'):
                c.review_static(root,plan,records)
            for change in [dict(publication='approved'),dict(source='old'),
                           dict(targets={}),dict(decision='hold')]:
                path.write_text(json.dumps(dict(review,**change)))
                with self.assertRaises(ValueError):
                    c.review_static(root,plan,records)
            path.write_text(json.dumps(review))
            self.assertTrue(c.review_static(root,plan,records))
            self.assertFalse(c.review_static(root,dict(plan,phase='candidate'),records))
            binary.write_bytes(b'legacy')
            with self.assertRaises(ValueError):
                c.review_static(root,plan,records)

    def test_direct_dependency_hint(self):
        from master import direct
        with tempfile.TemporaryDirectory() as tmp, patch('master.shutil.which', return_value='cc'), \
                patch('master.subprocess.run', side_effect=[None, subprocess.CalledProcessError(1,'cc')]):
            with self.assertRaisesRegex(ValueError,'GMP_ROOT.*MPFR_ROOT'):
                direct('macos/arm64/llvm',tmp,'libis.a','main.c',Path(tmp),['-DCMAKE_C_COMPILER=cc'])

    def test_delivered_guides(self):
        for suffix in ('.md', '.ja.md'):
            text = (c.ROOT / ('test/README' + suffix)).read_text()
            if 'LIBIS_PREVIEW_BEGIN' in text:
                text = c.public_test_guide(text)
            self.assertEqual(c.public_test_guide(text, delivered=True), text)
            for bad in ('LIBIS_PREVIEW_BEGIN', 'LIBIS_PREVIEW_END', '../matlab/preview/',
                        '../matlab/dist/preview/', 'LIBIS_PREVIEW_BEGIN' * 2):
                with self.assertRaises(ValueError):
                    c.public_test_guide(text + bad, delivered=True)
            with self.assertRaises(ValueError):
                c.public_test_guide(text)

    def test_preview_section(self):
        for suffix in ('.md', '.ja.md'):
            text = (c.ROOT / ('test/README' + suffix)).read_text()
            if 'LIBIS_PREVIEW_BEGIN' not in text:
                self.assertNotIn('../matlab/preview/', text)
                continue
            public = c.public_test_guide(text)
            self.assertNotIn('### Windows', public)
            self.assertIn('## MATLAB', public)
            for marker in ('LIBIS_PREVIEW_BEGIN', 'LIBIS_PREVIEW_END'):
                for replacement in ('', marker + ' --><!-- ' + marker):
                    with self.assertRaises(ValueError):
                        c.public_test_guide(text.replace(marker, replacement))

    def test_empty_sections(self):
        from runpy import run_path
        check = run_path(str(c.ROOT / 'test/docs/editions.py'))['check_sections']
        for tail in ('', '## Next', '# Parent', '<!-- hidden -->', '<a id="x"></a>'):
            with self.assertRaises(ValueError):
                check('## Empty\n' + tail + '\n', 'fixture')
        for body in ('### Child\ntext', '- item', '![image](file)', '| table |',
                     '```sh\n# comment\n```'):
            check('## Title\n' + body, 'fixture')

    def test_source_walkthrough(self):
        scripts = []
        for suffix in ('.md', '.ja.md'):
            text = (c.ROOT / ('cmake/distribution/SELECTION'+suffix)).read_text()
            route = text.split('## 4. ', 1)[0]
            self.assertEqual(route.count('candidate.py "$OUT"'), 1)
            self.assertEqual(route.count('--target source'), 1)
            positions = [route.index(token) for token in (
                'python3 -B - "$PLAN"', '## 2. ', '### 3.1 ', 'candidate.py "$OUT"',
                'final_audit.py --candidate', '### 3.2 ', '--target source',
                '### 3.3 ', '--target macos/arm64/appleclang --cmake-arg',
                '### 3.4 ', '### 3.5 ')]
            self.assertEqual(positions, sorted(positions))
            scripts.append([part.split(chr(96)*3)[0] for part in
                            route.split(chr(96)*3+'sh\n')[1:]])
        self.assertEqual(*scripts)

    def test_selected_status(self):
        r=dict(technical='incomplete', failed=[], checks={
            o+'|'+k:dict(status='passed') for o in ('zip','clone') for k in ('C:x','README:x')})
        keys=['C:x','README:x']
        self.assertEqual(a.exit_status(r),2)
        self.assertEqual(a.exit_status(r,keys),0)
        self.assertEqual(a.exit_status(dict(r,error='invalid'),keys),1)
        self.assertEqual(a.exit_status(dict(r,failed=['other']),keys),1)
        del r['checks']['clone|README:x']
        self.assertEqual(a.exit_status(r,keys),1)

    def test_static_record(self):
        target='windows/x64/msvc'
        rev='1'*40
        info=dict(source=rev,package_revision=rev,target=target,configuration='Release static',
                  bundled_dependencies=[],archive='lib/libis.lib',compiler='MSVC 19.44',
                  GMP='6.3.0',MPFR='4.2.2',sha256='2'*64)
        report=dict(scope='VM',build=info)
        c.verify_build_record(report,info,target,rev)
        for change in (dict(target='linux/x86_64/clang'),dict(source='3'*40),dict(package_revision='4'*40),
                       dict(archive='lib/libis.a'),dict(configuration='Debug'),dict(bundled_dependencies=['GMP']),
                       dict(sha256='0'*64),dict(GMP='6.2.0'),dict(MPFR='4.2.1'),dict(compiler='Clang')):
            with self.subTest(change=change), self.assertRaises(ValueError):
                c.verify_build_record(report,dict(info,**change),target,rev)
        for change in (dict(sha256='bad'),dict(GMP=''),dict(MPFR='4'),dict(compiler=' ')):
            bad=dict(info,**change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                c.verify_build_record(dict(report,build=bad),bad,target,rev)
        with self.assertRaises(ValueError):
            c.verify_build_record(dict(report,scope=''),info,target,rev)

    def matlab_tree(self):
        from shutil import copyfile
        from delivery_policy import matlab_sources, RUNTIME_LIST, SOURCE_LIST
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        tree = Path(tmp.name).resolve()
        for name in [RUNTIME_LIST, SOURCE_LIST, 'cmake/distribution/matlab-inputs.txt',
                     'matlab/README.md', 'matlab/README.ja.md', 'samples/matlab/project/README.md',
                     'samples/matlab/project/README.ja.md', *matlab_sources(c.ROOT)]:
            (tree/name).parent.mkdir(parents=True, exist_ok=True)
            copyfile(c.ROOT/name, tree/name)
        return tree

    def test_misplaced_activation_test(self):
        from delivery_policy import SOURCE_LIST, RUNTIME_LIST
        tree = self.matlab_tree()
        c.matlab_inputs(tree)
        old = 'test/matlab/test_activation_paths.m'
        new = 'test/setup/test_activation_paths.m'
        (tree/new).rename(tree/old)
        listing = tree/SOURCE_LIST
        listing.write_text(listing.read_text().replace(new, old))
        for developer in (True, False):
            with self.assertRaises(ValueError) as failure:
                c.matlab_inputs(tree, developer=developer)
            for name in (old, SOURCE_LIST, RUNTIME_LIST):
                self.assertIn(name, str(failure.exception))
        with self.assertRaisesRegex(ValueError, old):
            c.distribution.runtime(tree)

    def test_manifest_anomalies(self):
        from delivery_policy import SOURCE_LIST, RUNTIME_LIST, RUNTIME_DIRS, SAMPLES
        tree = self.matlab_tree()
        runtime, sources = tree/RUNTIME_LIST, tree/SOURCE_LIST
        original, dev = runtime.read_text(), sources.read_text()
        entry = original.splitlines(True)[0]
        helper = next(line for line in dev.splitlines(True) if line.endswith('test/setup/test_activation_paths.m\n'))
        for rt, src, message in (
                (original+entry, dev, 'Duplicate'),
                (original, dev+helper, 'Duplicate'),
                (original, dev+entry, 'Duplicate'),
                (original+helper, dev.replace(helper, ''), 'expected'),
                (original.replace(entry, ''), dev+entry, 'expected'),
                (original.replace(entry, ''), dev, 'Missing from'),
                (original, dev.replace(helper, ''), 'Missing from'),
                ('malformed\n'+original, dev, 'Invalid MATLAB entry'),
                (original, dev+helper.replace('test/setup/', '../'), 'Invalid MATLAB entry')):
            runtime.write_text(rt)
            sources.write_text(src)
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                c.matlab_inputs(tree)
        runtime.write_text(original)
        sources.write_text(dev)
        for folder in (*RUNTIME_DIRS, 'matlab', 'test/setup', 'setup/compat', 'matlab/unknown'):
            extra = tree/folder/'extra.m'
            extra.parent.mkdir(exist_ok=True)
            extra.touch()
            with self.subTest(folder=folder), self.assertRaisesRegex(ValueError, 'extra.m'):
                c.matlab_inputs(tree)
            extra.unlink()
        (tree/'samples/matlab/personal.m').touch()
        c.matlab_inputs(tree)
        self.assertNotIn('samples/matlab/personal.m', c.distribution.runtime(tree))
        for name in (min(SAMPLES), 'test/setup/test_activation_paths.m'):
            file = tree/name
            data = file.read_bytes()
            file.write_bytes(b'changed')
            with self.assertRaises(ValueError):
                c.matlab_inputs(tree)
            file.unlink()
            with self.assertRaises(ValueError):
                c.matlab_inputs(tree)
            file.write_bytes(data)

    def test_runtime_excludes_developer_files(self):
        from delivery_policy import RUNTIME_LIST, SOURCE_LIST
        tree = self.matlab_tree()
        files = c.distribution.runtime(tree)
        self.assertTrue(all(not name.startswith(('test/setup/', 'setup/')) for name in files))
        manifest = tree/RUNTIME_LIST
        before = manifest.read_text()
        for name in ('test/setup/test_activation_paths.m', 'libis.m', 'matlab/make.m',
                     'setup/libis_activate.m', 'matlab/tools/build_gateway.m'):
            self.assertNotIn(name, files)
            entry = next(line for line in (tree/SOURCE_LIST).read_text().splitlines(True)
                         if line.endswith('  '+name+'\n'))
            manifest.write_text(before+entry)
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, 'expected'):
                c.distribution.runtime(tree)

    def test_role_inventory(self):
        from shutil import copyfile
        with tempfile.TemporaryDirectory() as tmp:
            tree=Path(tmp)
            listing=Path('cmake/distribution/matlab-inputs.txt')
            original=(c.ROOT/listing).read_text()
            for name in [listing,'matlab/runtime.sha256','cmake/distribution/matlab-sources.sha256',
                         'matlab/README.md','matlab/README.ja.md',
                         'samples/matlab/project/README.md','samples/matlab/project/README.ja.md']:
                (tree/name).parent.mkdir(parents=True,exist_ok=True)
                copyfile(c.ROOT/name,tree/name)
            from delivery_policy import matlab_sources
            for name in matlab_sources(tree):
                (tree/name).parent.mkdir(parents=True,exist_ok=True)
                copyfile(c.ROOT/name,tree/name)
            c.matlab_inputs(tree)
            for drop in ('setup/setup.py','libis.m','setup/libis_activate.m','[user]','[developer]','matlab/make.m','matlab/multi_mex.c',
                         'matlab/tools/package.py','matlab/runtime.sha256','matlab/tools/native_links.py'):
                (tree/listing).write_text(original.replace(drop+'\n',''))
                with self.subTest(drop=drop), self.assertRaises(ValueError):
                    c.matlab_inputs(tree)
            for extra in ('matlab/make.m','matlab/../LICENSE','[user]','other.m','libis_start.m','libis_command.m'):
                (tree/listing).write_text(original+extra+'\n')
                with self.subTest(extra=extra), self.assertRaises(ValueError):
                    c.matlab_inputs(tree)
            (tree/listing).write_text(original)
            (tree/'matlab/multi_mex.c').write_bytes(b'changed')
            with self.assertRaises(ValueError):
                c.matlab_inputs(tree,developer=False)

    def test_private_kit_guide(self):
        guide=c.distribution.kit_guide(c.ROOT,'R2026b','mexw64').decode()
        self.assertIn('matlab/BUILD.md',guide)
        self.assertNotIn('](BUILD.md)',guide)
        self.assertIn('private test ZIP',guide)

    def test_routes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tree=Path(tmp)
            for directory in ('lib','matlab','cmake/distribution'):
                (tree/directory).mkdir(parents=True)
            target='linux/x86_64/clang'
            (tree/'cmake/distribution/targets.txt').write_text(target+'\n')
            plan=dict(phase='candidate',source='a'*40,c=[],mex={})
            checks='master.py verify --source master.py check --files '
            page=checks+'D1 HOLD '+plan['source']+' No prebuilt C libraries. Build MEX locally from source. |III Build|'
            guide='No MEX supplied. Users build MEX files locally. make('
            def write(text=page,matlab=guide,index=''):
                for name,value in [('README.md',text),
                        ('README.ja.md',checks+'D1 HOLD '+plan['source']+' C 静的版は未提供 |III ビルド|'),
                        ('matlab/README.md',matlab),('matlab/README.ja.md','MEX 未提供'),('lib/PACKAGES.md',index)]:
                    (tree/name).write_text(value,encoding='utf-8')
            write()
            c.verify_guides(tree,plan)
            for token in ('master.py verify --source','master.py check --files','D1 HOLD',plan['source'],'No prebuilt C libraries.','Build MEX locally from source.','|III Build|'):
                write(page.replace(token,''))
                with self.subTest(token=token), self.assertRaises(ValueError):
                    c.verify_guides(tree,plan)
            for token in ('<!-- LIBIS:DEV -->','<!-- kits begin -->','[C kits]','|I In place|','|II Copy|'):
                write(page+token)
                with self.assertRaises(ValueError):
                    c.verify_guides(tree,plan)
            for token in ('No MEX supplied.','Users build MEX files locally.','make('):
                write(matlab=guide.replace(token,''))
                with self.assertRaises(ValueError):
                    c.verify_guides(tree,plan)
            write(matlab=guide+'<!-- kit section -->')
            with self.assertRaises(ValueError):
                c.verify_guides(tree,plan)
            write(index='|['+target+']')
            with self.assertRaises(ValueError):
                c.verify_guides(tree,plan)
            write()
            with self.assertRaises(ValueError):
                c.verify_guides(tree,dict(plan,c=[target]))
            (tree/'lib'/target).mkdir(parents=True)
            (tree/'lib'/target/'libis.a').touch()
            with self.assertRaises(ValueError):
                c.verify_guides(tree,plan)

    def test_readme_mixed_console_failure(self):
        import runpy
        from contextlib import redirect_stdout
        script=Path(__file__).with_name('readme_run.py')
        run=subprocess.run
        def failed_command(command, **kwargs):
            return run([sys.executable,'-c',r"import os;os.write(1,b'\x97\x98 source inputs OK\n');raise SystemExit(7)"],**kwargs)
        output=io.StringIO()
        with patch.object(sys,'argv',[str(script)]), patch.object(subprocess,'run',failed_command), \
                redirect_stdout(output), self.assertRaises(subprocess.CalledProcessError) as error:
            runpy.run_path(str(script))
        self.assertEqual(error.exception.returncode,7)
        self.assertIn(r'\x97\x98 source inputs OK',output.getvalue())

    def test_mixed_console_encoding(self):
        import runpy
        from contextlib import redirect_stdout
        script=Path(__file__).with_name('matlab_project.py')
        run=subprocess.run
        def fake_matlab(command, **kwargs):
            return run([sys.executable,'-c',r"import os;os.write(1,b'\x82\xa0\nPROJECT_OK\n')"],**kwargs)
        output=io.StringIO()
        with patch.object(sys,'argv',[str(script),'--matlab',sys.executable,'--extension','mexw64']), \
                patch.object(subprocess,'run',fake_matlab), redirect_stdout(output):
            runpy.run_path(str(script))
        self.assertEqual(output.getvalue().count('PROJECT_OK'),2)
        self.assertIn(r'\x82',output.getvalue())

    def test_confirmation_scope(self):
        proof=dict(release='R2020a',update='Initial',checked_at='2020-05-01T00:00:00Z',
                   url='https://www.mathworks.com/help/matlab/release-notes.html')
        c.confirmation('R2020a',proof)
        with self.assertRaisesRegex(ValueError,'confirmation fields'):
            c.confirmation('R2020a',dict(proof,contract='private'))

    def test_restart_evidence(self):
        proof=dict(release='R2020a',update='Update 2',checked_at='2020-05-01T00:00:00Z')
        info=dict(release='R2020a',version='9.8 (R2020a) Update 2',architecture='win64',
                  extension='mexw64',api='R2018a',compiler='MSVC 19.1',scope='local-only',
                  createdUTC='2020-05-02T00:00:00Z',gateway='a'*64,classHash='b'*64,GMP='6.3.0',MPFR='4.2.2')
        def session(record):
            return 'LIBIS_MATLAB_STARTED\nGATEWAY PASS\nPROJECT_OK\nlibis doctor OK\nLOCAL_BUILD '+json.dumps(record)+'\n'
        first=session(info)
        self.assertEqual(a.local_build(first*2,'mexw64',proof),info)
        for change in (dict(gateway='f'*64),{'license'+'Number':'example'},dict(api='R2017b'),
                       dict(createdUTC='2020-04-01T00:00:00Z'),dict(architecture='maca64'),dict(MPFR='')):
            altered=session(dict(info,**change))
            with self.assertRaises(ValueError):
                a.local_build(first+altered,'mexw64',proof)
            if 'gateway' not in change:
                with self.assertRaises(ValueError):
                    a.local_build(altered*2,'mexw64',proof)
        for bad in (first,first+first.replace('GATEWAY PASS','')):
            with self.assertRaises(ValueError):
                a.local_build(bad,'mexw64',proof)
        for name in ('libis-build.json','libis-local-build.json','contract-review.json'):
            with self.assertRaises(ValueError):
                matlab_source_only(['doc/'+name])


class Delivery(unittest.TestCase):
    def test_locked_staging(self):
        from master import staged
        error=PermissionError('locked')
        error.winerror=32
        rename=Path.rename
        with tempfile.TemporaryDirectory() as tmp, patch('selftest.time.sleep') as sleep:
            dest=Path(tmp)/'out'
            calls=[]
            def busy(path,target):
                calls.append(path)
                if len(calls)==1:
                    raise error
                return rename(path,target)
            with patch.object(Path,'rename',busy), staged(dest) as stage:
                (stage/'result').write_bytes(b'ok')
            self.assertEqual((dest/'result').read_bytes(),b'ok')
            self.assertEqual(len(calls),2)
            dest=Path(tmp)/'occupied'
            sleep.side_effect=lambda _:dest.mkdir()
            with patch.object(Path,'rename',side_effect=error) as move:
                with self.assertRaises(FileExistsError), staged(dest):
                    pass
                move.assert_called_once()
            self.assertTrue(dest.is_dir())

    def test_kit_build_paths(self):
        from release import check_build_root
        from pack import check_private_paths
        profile='/'.join(('','Users','builder','a.c'))
        for text in ('C:'+profile, 'D:'+profile.upper().replace('/',chr(92)), profile):
            with self.subTest(text=text), self.assertRaises(ValueError):
                check_private_paths('library',text.encode())
        root=Path('C:/scratch/tmp123')
        for text in ('C:/scratch/tmp123/source/a.c',r'c:\scratch\tmp123\build\a.obj'):
            for enc in ('utf-8','utf-16-le'):
                with self.subTest(text=text,enc=enc), self.assertRaises(ValueError):
                    check_build_root(text.encode(enc),root)
        check_build_root(b'./source/src/core/array.c',root)
        check_private_paths('library',b'./source/src/core/array.c')

    def test_trial_timeout(self):
        for value in ('0', '-1', '14401'):
            with self.assertRaises(argparse.ArgumentTypeError):
                a.trial_timeout(value)
        for value in (1, 1800, 14400):
            self.assertEqual(a.trial_timeout(str(value)), value)
        report = {}
        with patch.object(a.subprocess, 'run', side_effect=a.subprocess.TimeoutExpired('trial', 7200)) as run:
            a.execute(report, 'test', ['trial'], Path('.'), Path('unused'), 'id', timeout=7200)
            self.assertEqual(run.call_args.kwargs['timeout'], 7200)
            self.assertEqual(report['test']['status'], 'timeout')

    def test_retained_workspace(self):
        import tempfile
        from release import build_workspace
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / "private build"
            with build_workspace(work) as path:
                (path / "evidence").write_bytes(b"ok")
            with self.assertRaises(FileExistsError):
                build_workspace(work)
            self.assertEqual((work / "evidence").read_bytes(), b"ok")

    def test_diagnostic_cleanup(self):
        import selftest
        error=PermissionError('busy')
        error.winerror=5
        with patch.object(selftest.tempfile,'TemporaryDirectory') as factory, patch.object(selftest.time,'sleep'):
            cleanup=factory.return_value.cleanup
            cleanup.side_effect=[error]*10+[None]
            with selftest.diagnostic_workspace():
                pass
            self.assertEqual(cleanup.call_count,11)
            cleanup.side_effect=error
            with self.assertRaises(PermissionError), selftest.diagnostic_workspace():
                pass
            cleanup.side_effect=PermissionError('unrelated')
            with self.assertRaisesRegex(PermissionError,'unrelated'), selftest.diagnostic_workspace():
                pass
            cleanup.side_effect=None
            with self.assertRaisesRegex(ValueError,'test failure'), selftest.diagnostic_workspace():
                raise ValueError('test failure')

    def test_classification(self):
        trials={key:dict(status=status) for key,status in
                [('ok','passed'),('bad','failed'),('pending','not_run')]}
        for state in ('BLOCKED','NOT_APPLICABLE','EXCLUDED','POST_PUBLICATION'):
            item=dict(state=state,reason='local trial')
            result=a.classify(trials,{'pending':item})
            self.assertEqual(result['pending'],item)
            self.assertEqual(trials['pending']['status'],'not_run')
            for key in ('ok','bad','unknown'):
                with self.assertRaises(ValueError):
                    a.classify(trials,{key:item})
        for item in [dict(state='PASS',reason='skip'),dict(state='BLOCKED',reason=' ')]:
            with self.assertRaises(ValueError):
                a.classify(trials,{'pending':item})

    def test_source_failure_before_and_after_detection(self):
        for origin in ('zip|', 'clone|'):
            planned = origin+'C:source:linux/x86_64/clang'
            policy = dict(inventory='hash', required=[planned], blocked=[], post_publication=[])
            for key in (origin+'C:source', planned):
                tests = {planned:dict(status='not_run')}
                tests[key] = dict(status='failed')
                self.assertEqual(a.outcome(tests, a.supplied_keys(tests)), 'not_applicable')
                self.assertEqual(a.outcome(tests, tests), 'failed')
                self.assertEqual(a.classify(tests, {})[key]['state'], 'FAIL')
                self.assertEqual(a.release_summary(tests, policy, 'hash')['release_scope_tests'],
                                 'failed' if key == planned else 'incomplete')
                tests[origin+'C:macos/arm64/appleclang'] = dict(status='passed')
                self.assertEqual(a.outcome(tests, a.supplied_keys(tests)), 'passed')

    def test_scoped_results(self):
        required = [f'{o}|{k}:macos/{n}' for o in ('zip','clone')
                    for k in ('C','README') for n in range(4)]
        supplied = set(required)
        required += [o+'|MATLAB:source:mexmaca64' for o in ('zip','clone')]
        later = [f'zip|C:source:other/{n}' for n in range(28)]
        blocked = [o+'|MATLAB:source:mexmaci64' for o in ('zip','clone')]
        policy = dict(inventory='hash', required=required, post_publication=later, blocked=blocked)
        tests = {k:dict(status='not_run') for k in required+later+blocked}
        for k in required:
            tests[k]['status'] = 'passed'
        def summary():
            return a.release_summary(tests, policy, 'hash')
        self.assertEqual(a.supplied_keys(tests), supplied)
        self.assertEqual(a.outcome(tests, supplied), 'passed')
        self.assertEqual(a.outcome(tests, []), 'not_applicable')
        self.assertEqual(summary()['release_scope_passed'], 18)
        self.assertEqual(summary()['release_scope_tests'], 'passed')
        self.assertEqual(a.outcome(tests, tests), 'incomplete')
        after = dict(state='POST_PUBLICATION', reason='native')
        wait = dict(state='BLOCKED', reason='hardware')
        a.classify(tests, {later[0]:after, blocked[0]:wait}, policy)
        tests[required[0]]['status'] = 'not_run'
        self.assertEqual(summary()['release_scope_tests'], 'incomplete')
        self.assertEqual(summary()['release_scope_unexecuted'], 1)
        for k,item in [(required[0],after),(blocked[0],after),(later[0],wait)]:
            with self.assertRaises(ValueError):
                a.classify(tests, {k:item}, policy)
        tests[required[0]]['status'] = 'failed'
        self.assertEqual(summary()['release_scope_tests'], 'failed')
        self.assertEqual(summary()['release_scope_failed'], 1)
        for change in [dict(inventory='old'), dict(required=required[:-1]),
                       dict(blocked=blocked*2), dict(required=later,post_publication=required)]:
            with self.assertRaises(ValueError):
                a.release_summary(tests, {**policy, **change}, 'hash')
        for row in tests.values():
            row['status'] = 'passed'
        self.assertEqual(a.outcome(tests, tests), 'passed')

    def test_local_audit(self):
        import final_audit as audit
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp).resolve()
            tree=base/'candidate'
            tree.mkdir()
            (tree/'LICENSE').write_bytes(b'example')
            index=c.snapshot(tree)
            audit.exact(tree,index)
            for name in ('Thumbs.db','extra.txt'):
                (tree/name).touch()
                with self.assertRaises(ValueError):
                    audit.exact(tree,index)
                (tree/name).unlink()
            (tree/'LICENSE').write_bytes(b'changed')
            with self.assertRaises(ValueError):
                audit.exact(tree,index)


    @classmethod
    def setUpClass(cls):
        cls.rev=c.git('rev-parse','HEAD').decode().strip()
        cls.known=(c.ROOT/'cmake/distribution/targets.txt').read_text().splitlines()
        cls.empty=dict(phase='candidate',source=cls.rev,c=[],mex={},stable=None,
                       omissions={k:dict(reason='test only',tested=False,status='unbuilt')
                                  for k in c.omissions(cls.known,[],{})})

    def test_matlab_options(self):
        from master import matlab_options
        flags=['-GNinja','-DGMP_ROOT:PATH=/依存 先/gmp','-DMPFR_ROOT=/opt/mpfr']
        self.assertEqual(matlab_options(flags),dict(Generator='Ninja',GMP_ROOT='/依存 先/gmp',MPFR_ROOT='/opt/mpfr'))
        for arg in ('-G','-DUNKNOWN=ON','-DGMP_ROOT=','-DGMP_ROOT=other','-Ax64'):
            with self.assertRaises(ValueError):
                matlab_options(flags+[arg])

    def test_platform_independent_inventory(self):
        import pack
        import handoff
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {
                'GIT_CONFIG_COUNT':'1','GIT_CONFIG_KEY_0':'core.autocrlf','GIT_CONFIG_VALUE_0':'true'}):
            name='src/isys.h'
            expected=c.git('show',self.rev+':'+name)
            for export in (c.git,pack.git):
                with ZipFile(io.BytesIO(export('archive','--format=zip',self.rev,name))) as z:
                    self.assertEqual(z.read(name),expected)
            path=Path(tmp)/'kit.zip'
            handoff.git(c.ROOT,'archive','--format=zip','-o',str(path),self.rev,name)
            with ZipFile(path) as z:
                self.assertEqual(z.read(name),expected)
            c.write(Path(tmp)/'manifest',self.empty)
            self.assertNotIn(b'\\r', (Path(tmp)/'manifest').read_bytes())

    def test_development_archive_exclusions(self):
        tracked=set(c.git('ls-files','lib').decode().splitlines())
        from register_static import BASE, LEDGERS, filename
        allowed = BASE | LEDGERS | {t+'/'+filename(t) for t in self.known}
        self.assertLessEqual(tracked, {'lib/'+item for item in allowed})
        self.assertEqual(len(set(self.known)),10)
        for item in list(allowed)+['dist/example.zip','PACKAGES.md','libis.a','unknown/cpu/cc/libis.a',
                                   'windows/x64/msvc/libis.a','linux/x86_64/clang/libis.lib']:
            self.assertEqual(subprocess.run(['git','check-ignore','--no-index','-q','lib/'+item],
                                           cwd=c.ROOT).returncode,int(item in allowed),item)

    def test_source_tree_rejects_old_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            tree=Path(tmp)
            c.source_tree(tree,self.rev)
            for name in ('MASTER.json','TESTS.json','SHA256SUMS','PACKAGES.md',
                         'libis.a','libis.lib','old.zip','dist/old.ZIP','renamed.bin','old.json'):
                file=tree/'lib'/name
                file.parent.mkdir(exist_ok=True)
                file.write_bytes(b'old')
                with self.subTest(name=name), self.assertRaisesRegex(ValueError,'unexpected C kit'):
                    c.verify_source(tree,only=True)
                file.unlink()

    def test_kit_header_inventory(self):
        expected={'include/a.h':b'a','include/b.h':b'b'}
        with tempfile.TemporaryDirectory() as tmp:
            archive=Path(tmp)/'fixture.zip'
            for files in (expected,{'include/a.h':b'a'},dict(expected,**{'include/b.h':b'old'}),
                          dict(expected,**{'include/internal.h':b'x'})):
                with ZipFile(archive,'w') as z:
                    for name,data in files.items():
                        z.writestr(name,data)
                if files==expected:
                    c.verify_kit_headers(archive,expected,'fixture')
                else:
                    with self.assertRaisesRegex(ValueError,'nonuniform headers'):
                        c.verify_kit_headers(archive,expected,'fixture')

    def test_omission_states(self):
        for status in ('unbuilt','pending','hold','untested','failed','excluded'):
            reasons=dict(self.empty['omissions'])
            reasons[self.known[0]]=dict(reason='example',status=status,tested=status=='failed')
            c.selection(dict(self.empty,omissions=reasons))
        for status in ('failed','unknown'):
            reasons[self.known[0]]=dict(reason='example',status=status,tested=False)
            with self.assertRaises(ValueError):
                c.selection(dict(self.empty,omissions=reasons))

    def test_pin(self):
        self.assertEqual(c.selection(self.empty)['source'],self.rev)
        for changes in [dict(source='HEAD'),dict(omissions={}),dict(phase='unknown')]:
            with self.assertRaises(ValueError):
                c.selection(dict(self.empty,**changes))

    def test_release_policy(self):
        plan = dict(self.empty, phase='release')
        self.assertEqual(c.selection(plan)['phase'], 'release')
        for invalid in [dict(source='HEAD'), dict(omissions={}), dict(mex={'mexmaca64':{}}),
                        dict(stable='R2026b'), dict(confirmation={})]:
            with self.assertRaises(ValueError):
                c.selection(dict(plan, **invalid))

    def test_matlab_source_policy(self):
        reasons = {k:v for k,v in self.empty['omissions'].items() if k in self.known}
        plan = c.selection(dict(self.empty, omissions=reasons))
        self.assertEqual(set(reasons), set(self.known))
        for ext in c.PLATFORMS:
            self.assertEqual(plan['omissions'][ext]['status'], 'excluded')
            with self.assertRaisesRegex(ValueError, 'D1-4'):
                c.selection(dict(self.empty, mex={ext:['macos/arm64/appleclang/R2018a']}))
        for change in (dict(stable='R2026b'),dict(confirmation={}),dict(mex={'mexw64':[]})):
            with self.assertRaisesRegex(ValueError, 'D1-4'):
                c.assemble(None,dict(self.empty,**change),None)

    def test_mex_storage(self):
        # Check the index too: a force-added file can still match an ignore rule.
        tracked = set(c.git('ls-files', '-z').decode().split('\0')) - {''}
        matlab_source_only(tracked - {'matlab/preview/README.md','matlab/preview/README.ja.md'})
        cases = ['matlab/bin/R2030a/mexmaca64/compiler/R2018a/multi_mex.mexmaca64',
                 'matlab/preview/R2030a/mexw64/compiler/R2018a/multi_mex.mexw64',
                 'copy.mexa64', 'copy.mexmaci64', 'matlab/dist/new.zip',
                 'matlab/dist/preview/new.sha256']
        sources = ['matlab/multi_mex.c', 'matlab/make.m', 'matlab/bin/libis_setup.m']
        result = subprocess.run(['git','check-ignore','--no-index','--stdin'],
                                cwd=c.ROOT, input='\n'.join(cases+sources)+'\n',
                                text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(set(result.stdout.splitlines()), set(cases))
        self.assertTrue(set(sources) <= tracked)

    def test_matlab_handoff(self):
        matlab_source_only(['matlab/make.m','matlab/multi_mex.c','matlab/c/multi.h',
                            'lib/dist/c.zip','lib/macos/arm64/appleclang/libis.a'])
        for name in ('matlab/dist/test.zip','matlab/preview/README.md','matlab/bin/libmx.dll',
                     'src/c_mexapi_version.c','matlab/mex.h','matlab/version.o','other/MULTI.MEXW64'):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, 'D1-4'):
                matlab_source_only([name])
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'handoff'
            with patch('handoff.master_commit',return_value=self.rev), patch('handoff.git',
                    side_effect=['https://github.com/amath-doshisha/libis','matlab/dist/test.zip']):
                with self.assertRaisesRegex(ValueError, 'D1-4'):
                    prepare(out)
            self.assertFalse(out.exists())

    def test_partial(self):
        keys=c.omissions(self.known,[],{'mexmaca64':['macos/arm64/appleclang/R2018a']})
        self.assertIn('mexmaca64/macos/arm64/appleclang/R2017b',keys)
        self.assertNotIn('mexmaca64/macos/arm64/appleclang/R2018a',keys)

    def test_mock_release_rejected(self):
        proof=dict(release='R2099a',checked_at='2020-01-01T00:00:00Z',update='Initial',
                   url='https://www.mathworks.com/products/new_products/latest_features.html')
        with self.assertRaises(ValueError):
            c.selection(dict(self.empty,phase='development',omissions={},confirmation=proof,
                             stable='R2099a',mex={'mexmaca64':['macos/arm64/appleclang/R2018a']}))

    def test_receipt(self):
        with tempfile.TemporaryDirectory() as folder:
            record=receipt(Path(folder),self.rev,{})
            self.assertEqual(record['targets'],{})
            self.assertEqual(record['branch'],'master')
            self.assertEqual(record['publication'],'HOLD')

    def test_missing_routes(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/'C.log'
            log.write_text('exit zero alone')
            with self.assertRaises(ValueError):
                a.validate_result('C:source',dict(status='passed',exit=0,log=log.name,sha256=c.digest(log)),Path(tmp))

    def test_platform_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            plan=root/'plan'
            plan.write_text(json.dumps(self.empty))
            args=argparse.Namespace(tree=root/'tree',out=root/'results',work=root,plan=plan,
                                      target=None,mex=None,build_confirmed=None,merge=[])
            args.out.mkdir()
            with patch.object(c,'audit',return_value=0),patch.object(c,'snapshot',return_value={}),patch.object(a,'inspect_received',return_value={'zip':'passed'}):
                initial={'checks':{}}
                a.run(args,initial)
                self.assertEqual(initial['technical'],'incomplete')
                self.assertEqual(len(initial['unexecuted']),2*(2*len(self.known)+len(c.PLATFORMS)))
                for i,key in enumerate(initial['checks']):
                    log=root/f'{i}.log'
                    label=key.split('|')[1]
                    details=dict(target='source',detected=label.split(':')[-1],routes={'III':{'status':'passed'}})
                    proof=dict(release='R2020a',checked_at='2020-09-30T00:00:00Z',update='Initial',
                               url='https://www.mathworks.com/help/matlab/release-notes.html')
                    ext=label.split(':')[-1]
                    arch={'mexw64':'win64','mexa64':'glnxa64','mexmaci64':'maci64','mexmaca64':'maca64'}
                    info=dict(release='R2020a',version='9.8 (R2020a)',architecture=arch.get(ext),
                              extension=ext,api='R2018a',compiler='Clang 19.1',scope='local-only',
                              createdUTC='2020-10-01T00:00:00Z',gateway='a'*64,classHash='b'*64,GMP='6.3.0',MPFR='4.2.2')
                    sessions=('LIBIS_MATLAB_STARTED\nGATEWAY PASS\nPROJECT_OK\nlibis doctor OK\nLOCAL_BUILD '+json.dumps(info)+'\n')*2
                    log.write_text('TRANSPORT '+key.split('|')[0]+'\nINVENTORY '+initial['inventory']+'\nREADME PLATFORM '+label.split(':')[-1]+'\nSTABLE '+json.dumps(proof)+'\nROUTES '+json.dumps(details)+'\ndifference = 1\nREADME PASS source\n'+sessions+'MATLAB PASS '+label)
                    record=dict(initial,checks={key:dict(status='passed',exit=0,details=details,log=log.name,
                                                       sha256=c.digest(log))})
                    f=root/f'{i}.json'
                    f.write_text(json.dumps(record))
                    args.merge.append(f)
                result={'checks':{}}
                a.run(args,result)
                self.assertEqual(result['technical'],'passed')
                self.assertEqual(result['rights'],'D1 HOLD')
                self.assertEqual(set(initial['matlab_source'].values()),{'not_run'})
                self.assertEqual(result['matlab_source'],dict.fromkeys(initial['matlab_source'],'passed'))
                # A source README log from another architecture cannot count twice.
                oldkey=next(k for k in initial['checks'] if k.startswith('zip|README:'))
                original=args.merge[list(initial['checks']).index(oldkey)]
                wrong=json.loads(original.read_bytes())
                nextkey=next(k for k in initial['checks'] if k.startswith('zip|README:') and k!=oldkey)
                wrong['checks'][nextkey]=wrong['checks'].pop(oldkey)
                extra=root/'wrong.json'
                extra.write_text(json.dumps(wrong))
                previous=args.merge
                args.merge=[extra]
                with self.assertRaisesRegex(ValueError,'README platform'):
                    a.run(args,{'checks':{}})
                args.merge=previous
                args.merge.append(args.merge[0])
                with self.assertRaises(ValueError):
                    a.run(args,{'checks':{}})


if __name__=='__main__':
    unittest.main()

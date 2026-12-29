# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise twelve delivery shapes in disposable trees with inert payloads, never executable code."""
import traceback
from unittest.mock import patch
import contextlib
from hashlib import sha256
import io
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'cmake/distribution'))
import candidate as c
from license_bundle import source_documents


def hashed(data):
    return sha256(data).hexdigest()


def archive(path, files, info):
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = dict(files, **{'BUILD.json': json.dumps(info).encode()})
    with ZipFile(path, 'w') as z:
        for key, data in rows.items():
            z.writestr(key, data)
        z.writestr('SHA256SUMS', ''.join(f'{hashed(rows[n])}  {n}\n' for n in sorted(rows)))


def exercise(tmp):
    rev = c.git('rev-parse','HEAD').decode().strip()
    src = tmp/'source'
    src.mkdir()
    c.source_tree(src, rev)
    known = (src/'cmake/distribution/targets.txt').read_text().splitlines()
    docs = source_documents(lambda n:(src/n).read_bytes())
    legal = c.digest(src/'cmake/legal.sha256')
    common = dict(license_manifest_sha256=legal, redistribution='hold')
    fixture = b'NONEXECUTABLE TEST DATA'
    records = {}
    for target in known:
        base = tmp/'objects'/target
        base.mkdir(parents=True)
        binary = base/('libis.lib' if target.endswith(('/msvc','/clang-cl')) else 'libis.a')
        binary.write_bytes(fixture)
        name = 'lib/'+binary.name
        z = base/f"libis-src{rev[:8]}-pkg{rev[:8]}-{target.replace('/', '-')}.zip"
        files = {'share/doc/libis/'+k:v for k,v in docs.items()}
        files.update({'include/'+p.name:p.read_bytes() for p in (src/'include').glob('*.h')})
        for k in ('README.md README.ja.md INSTALL.md INSTALL.ja.md regression/CMakeLists.txt '
                  'regression/numerical/interval_operations.c regression/numerical/complex_qr.c '
                  'regression/numerical/irpow.c client/check.cmake client/diagnose.c client/kit.h.in '
                  'client/main.c client/CMakeLists.txt lib/cmake/libis/libisConfig.cmake '
                  'share/libis/samples/CMakeLists.txt').split():
            files[k] = fixture
        files[name] = fixture
        info = dict(common, source=rev, package_revision=rev, target=target, archive=name,
                    sha256=hashed(fixture), compiler='fixture', GMP='6.3.0', MPFR='4.2.2')
        archive(z, files, info)
        records[target] = (dict(info, tests={'samples':7,'client':2,'regression':14},
                           status='passed', environment='inert structural fixture only',
                           archive_sha256=hashed(fixture), zip_sha256=c.digest(z)), binary, z)
    all_mex = {ext:[t+'/'+api for t in known if t.startswith(prefix)
                    for api in ('R2017b','R2018a')] for ext,prefix in c.PLATFORMS.items()}
    files = dict(docs, **c.distribution.runtime(src.resolve()))
    for n in ('matlab/README.md','matlab/DISTRIBUTION.md'):
        files[n] = (src/n).read_bytes()
    files['README.md'] = (src/'matlab/INSTALL.md').read_bytes()
    def check_staged_guides(tree):
        subprocess.run([sys.executable, '-B', 'cmake/distribution/master.py',
                        'verify', '--build-inputs'], cwd=tree, check=True)
        subprocess.run([sys.executable, '-B', 'test/matlab/check_setup.py',
                        'Safety.test_documented_commands', 'Safety.test_matlab_interfaces',
                        'Safety.test_worker_contract', 'Safety.test_single_matlab_entry',
                        'Safety.test_compatibility_wrappers', 'Safety.test_entry_arguments',
                        'Safety.test_update_destinations', 'Safety.test_empty_destinations',
                        'Safety.test_activation_cleanup', 'Safety.test_activation_error_ids',
                        'Safety.test_early_manifest_failure', 'Safety.test_verifier_inventory_contract'],
                       cwd=tree, check=True)
        subprocess.run([sys.executable, '-B', 'test/matlab/check_distribution.py'],
                       cwd=tree, check=True)

    # Exercise the section removal unique to candidate mode without binaries.
    source_case = tmp/'case-source-only'
    source_case.mkdir()
    plan = c.selection(dict(phase='candidate', source=rev, c=[], mex={}, stable=None,
                            omissions={t: dict(reason='layout fixture', status='excluded',
                                               tested=False) for t in known}))
    c.assemble(source_case, plan, tmp)
    check_staged_guides(source_case)
    print('PASS source-only candidate guides')
    release_case = tmp/'case-release'
    release_case.mkdir()
    c.assemble(release_case, c.selection(dict(plan, phase='release')), tmp)
    for folder in ('', 'lib', 'matlab'):
        for suffix in ('', '.ja'):
            page = (release_case/folder/f'README{suffix}.md').read_text()
            if 'HOLD' in page.splitlines()[0] or 'D1 HOLD' in page:
                raise ValueError('candidate label in release')
    print('PASS source-only release guides')

    def trial(i,j):
        tree = tmp/f'case-{i}-{j}'
        tree.mkdir()
        subset = [[],known[:1],known,[t for t in known if t.startswith('macos/')]][i]
        mex = [{},{'mexmaca64':all_mex['mexmaca64'][:1]},all_mex][j]
        # Inert payloads must not be accepted as confirmed releases.
        plan=dict(phase='development',source=rev,c=subset,mex=mex,stable='R2020a' if mex else None,omissions={})
        if i == 3:
            c.check(len(subset)==4, 'review macOS coverage')
            plan['omissions'] = {t:dict(reason='Use route III',reason_ja='方式 III を使用',
                                        status='unbuilt',tested=False)
                                 for t in known if t not in subset}
        if mex:
            plan['confirmation']=dict(release='R2020a',update='Initial',checked_at='2020-06-01T00:00:00Z',
                url='https://www.mathworks.com/help/matlab/release-notes.html')
        plan=c.selection(plan)
        for ext, entries in mex.items():
            binaries = []
            data = files.copy()
            data.update(c.distribution.kit_documents(src,plan['stable'],ext))
            for entry in entries:
                target,api = entry.rsplit('/',1)
                variant = 'universal' if 'universal2' in target else target.split('/')[-1]
                name = f'matlab/bin/R2020a/{ext}/{variant}/{api}/multi_mex.{ext}'
                data[name] = fixture
                evidence=tmp/'evidence'/Path(name).parent
                evidence.mkdir(parents=True,exist_ok=True)
                stamp='2020-06-02 00:00:00 +0000'
                c.write(evidence/'acceptance.json',dict(target=target,api=api,source=rev,release='R2020a',
                    extension=ext,gateway=hashed(fixture),classHash=c.digest(src/'matlab/@multi/multi.m'),
                    compiler='fixture',created=stamp,started=stamp,matlabVersion='fixture R2020a'))
                binaries.append(dict(target=target,api=api,file=name,sha256=hashed(fixture),
                                library_sha256=hashed(fixture),source=rev,GMP='6.3.0',MPFR='4.2.2',
                                direct_dependencies={'gmp':[], 'mpfr':[]}))
                binaries[-1]['dependency_details'] = c.distribution.metadata(binaries[-1])
            z = tmp/'mex'/f'libis-matlab-R2020a-{ext}.zip'
            archive(z,data,dict(common,dependency_policy=c.distribution.policy(),binaries=binaries,preview=False,extension=ext,release='R2020a'))
            z.with_suffix('.sha256').write_text(c.digest(z)+'  '+z.name+'\n')
        with contextlib.redirect_stdout(io.StringIO()):
            with patch.object(c,'c_record',side_effect=lambda work,name,revision:records[name]):
                c.assemble(tree,plan,tmp)
        check_staged_guides(tree)
        c.check((tree/'DELIVERY.json').is_file(),'missing receipt')
        for ext in mex:
            c.check(c.distribution.kit_guide(src,plan['stable'],ext)==
                    c.distribution.kit_guide(tree,plan['stable'],ext),'MATLAB kit guide changed during staging')
        if i == 3:
            for suffix,good,bad in [('', 'Use route III','方式 III を使用'),
                                    ('.ja','方式 III を使用','Use route III')]:
                lines=(tree/f'README{suffix}.md').read_text(encoding='utf-8').splitlines()
                for t in set(known)-set(subset):
                    row, = [line for line in lines if line.startswith('|'+t+'|')]
                    c.check(good in row and bad not in row and row.endswith('|III|'),row)
        actual = {p.parent.relative_to(tree/'lib').as_posix() for p in (tree/'lib').rglob('libis.*')
                  if p.suffix in ('.lib','.a')}
        c.check(actual == set(subset),actual)
        c.check(len(list((tree/'matlab/bin').rglob('multi_mex.*'))) == sum(map(len,mex.values())),mex)
        c.check(len(list((tree/'matlab/dist').glob('*.zip'))) == len(mex),'ZIP selection')
        print('PASS layout C',len(subset),'MEX platforms',len(mex))
    failures=[]
    for i,j in product(range(4),range(3)):
        try:
            trial(i,j)
        except Exception:
            failures.append((i,j))
            traceback.print_exc()
    print(f'{12-len(failures)}/12 development layouts and guide checks; no fixture binary was executed', failures)
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as folder:
        exercise(Path(folder).resolve())

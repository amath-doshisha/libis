# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Assemble a fresh, offline evaluation tree. No network, publication or in-place updates."""
import argparse
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from master import matlab_inputs, ROOT, check, digest, staged, verified, verify_source, inventory
sys.path.insert(0, str(ROOT/'matlab/tools'))
import distribution
import pack
from verify_kit import verify

META = 'cmake/distribution/selection.json'
PLATFORMS = {'mexmaca64': 'macos/', 'mexmaci64': 'macos/universal2/',
             'mexa64': 'linux/x86_64/', 'mexw64': 'windows/x64/'}


def write(file, value):
    file.write_bytes((json.dumps(value, indent=2, sort_keys=True)+'\n').encode('utf-8'))


def git(*args):
    return subprocess.check_output(['git', '-c', 'core.autocrlf=false', *args], cwd=ROOT)


def omissions(known, targets, mex):
    missing=(set(known)-set(targets)) | (set(PLATFORMS)-set(mex))
    for ext,rows in mex.items():
        for target in known:
            if target.startswith(PLATFORMS[ext]):
                for api in ('R2017b','R2018a'):
                    if target+'/'+api not in rows:
                        missing.add(ext+'/'+target+'/'+api)
    return missing


STATES={'unbuilt':'未生成','pending':'検証中','hold':'提供保留','untested':'検査未実施','failed':'検査失敗','excluded':'配布対象外'}


def public_test_guide(text, *, delivered=False):
    begin, end = '<!-- LIBIS_PREVIEW_BEGIN -->', '<!-- LIBIS_PREVIEW_END -->'
    if delivered:
        check('LIBIS_PREVIEW_' not in text and 'matlab/preview/' not in text
              and 'matlab/dist/preview/' not in text, 'unexpected preview in delivery')
        return text
    lines = text.splitlines(True)
    check(text.count(begin) == text.count(end) == 1, 'expected one preview block')
    start, stop = (lines.index(marker + '\n') for marker in (begin, end))
    block = lines[start+1:stop]
    check(start < stop and block and block[0].startswith('### ') and
          sum(line.startswith('#') for line in block) == 1 and
          any('../matlab/preview/' in line for line in block), 'invalid preview section')
    result = ''.join(lines[:start]) + ''.join(lines[stop+1:]).lstrip('\n')
    check('../matlab/preview/' not in result and '../matlab/dist/preview/' not in result,
          'preview link outside marked block')
    return result


def confirmation(stable,proof):
    check(re.fullmatch("R[0-9]{4}[ab]",stable),"invalid release")
    from datetime import datetime, timezone
    check(isinstance(proof,dict) and set(proof)=={'release','checked_at','url','update'},
          'unexpected stable confirmation fields')
    checked=datetime.fromisoformat(proof.get('checked_at','').replace('Z','+00:00'))
    check(proof.get('release')==stable and
          proof.get('url') in ('https://www.mathworks.com/products/new_products/latest_features.html',
                                'https://www.mathworks.com/help/matlab/release-notes.html') and
          checked.tzinfo and int(stable[1:5])<=checked.year and
          checked<=datetime.now(timezone.utc) and
          re.fullmatch(r'(Update [0-9]+|Initial)',proof.get('update','')), 'stable confirmation missing')


def matlab_policy(config):
    if config.get('phase', 'candidate') != 'development':
        check(config['mex'] == {} and config['stable'] is None and 'confirmation' not in config,
              'D1-4: MATLAB source only, set mex={} and stable=null and omit confirmation')


def selection(config):
    check(set(config) <= {'source','c','mex','stable','phase','omissions','confirmation'}
          and {'source','c','mex','stable'} <= set(config), 'unexpected selection fields')
    phase = config.get('phase','candidate')
    check(phase in ('development','candidate','release'), 'unknown distribution phase')
    matlab_policy(config)
    rev = config['source']
    check(phase=='development' or rev!='HEAD','candidate requires a pinned revision')
    check(rev == 'HEAD' or re.fullmatch('[0-9a-f]{40}', rev), 'use a full commit ID')
    try:
        rev = git('rev-parse', '--verify', rev+'^{commit}').decode().strip()
    except subprocess.CalledProcessError as exc:
        raise ValueError('source commit unavailable: use the original development repository '
                         'for reproduction or pin a local commit in a new plan') from exc
    known = git('show', rev+':cmake/distribution/targets.txt').decode().splitlines()
    targets, mex, stable = config['c'], config['mex'], config['stable']
    check(isinstance(targets, list) and len(targets) == len(set(targets))
          and set(targets) <= set(known), 'invalid C selection')
    check(isinstance(mex, dict) and set(mex) <= PLATFORMS.keys(), 'invalid MEX platforms')
    if mex:
        check(isinstance(stable, str) and re.fullmatch('R[0-9]{4}[ab]', stable),
              'confirm latest stable MATLAB release before staging')
    else:
        check(stable is None, 'no MEX: set stable to null')
    for ext, entries in mex.items():
        check(isinstance(entries, list) and entries and len(set(entries)) == len(entries), ext)
        for item in entries:
            target, api = item.rsplit('/', 1)
            check(target in known and target.startswith(PLATFORMS[ext])
                  and api in ('R2017b', 'R2018a'), item)
    reasons = config.get('omissions', {})
    missing = omissions(known,targets,mex)
    check(isinstance(reasons,dict) and set(reasons)<=missing, 'unexpected omissions')
    if phase in ('candidate','release'):
        reasons = reasons.copy()
        for ext in PLATFORMS:
            reasons.setdefault(ext, dict(reason='MATLAB source only. Build MEX locally.',
                                         reason_ja='MATLAB はソースのみ提供。利用者の環境で MEX を生成',
                                         status='excluded', tested=False))
        check(set(reasons)==missing,'missing omissions: '+str(sorted(missing-set(reasons))))
    for key, item in reasons.items():
        check(isinstance(item,dict) and (set(item)-{'reason_ja'}=={'reason','tested','status'} or
              (phase=='development' and set(item)=={'reason','tested'})) and
              item.get('status','excluded') in STATES and
              (item.get('status','excluded') in ('excluded','hold','pending') or item['tested']==(item['status']=='failed')) and
              type(item['tested']) is bool and
              all(isinstance(text,str) and text==text.strip() and
                  re.fullmatch(r'[^|<>\r\n]{1,200}',text)
                  for text in (item['reason'], item.get('reason_ja',item['reason']))),key)
    if mex:
        proof=config.get('confirmation',{})
        confirmation(stable,proof)
    return dict(config, source=rev,phase=phase,omissions=reasons)


def source_tree(tree, rev):
    # Export only tracked inputs. Never overlay a previously populated output tree.
    with ZipFile(io.BytesIO(git('archive', '--format=zip', rev))) as z:
        manifests = {'DELIVERY.json', 'INPUTS.json'}
        present = manifests.intersection(z.namelist())
        check(not present or present == manifests, 'incomplete distribution metadata')
        if present:
            record = json.loads(z.read('DELIVERY.json'))
            plan = json.loads(z.read(META))
            check(record.get('schema') == 1 and plan.get('phase') in ('candidate','release')
                  and record.get('source') == plan['source'], 'invalid distribution metadata')
            from hashlib import sha256
            for path in ('INPUTS.json', 'test/README.md', 'test/README.ja.md'):
                check(record['files'].get(path) == sha256(z.read(path)).hexdigest(), path)
        for item in z.infolist():
            name = item.filename
            if name in manifests:
                continue
            if name.startswith('lib/') and name not in ('lib/README.md','lib/README.ja.md','lib/legacy.mk'):
                continue
            if item.is_dir() or name.startswith(( 'matlab/dist/', 'matlab/preview/',
                                                  'matlab/bin/R', 'private/', 'ChatGPT/', 'ex/')):
                continue
            check(not re.search(r'(?i)(?:unverified|local-only|[.](?:a|lib|dll|exe|zip|o|obj|mex\w+|dylib|so(?:\.\d+)*))$', name), name)
            check((item.external_attr >> 16) & 0o170000 != 0o120000, name)
            path = Path(z.extract(item, tree))
            if item.external_attr >> 16 & 0o111:
                path.chmod(0o755)
    if present:
        # The staged sources have no delivery identity until assemble seals them.
        write(tree/META, dict(source='HEAD', phase='development', c=[], mex={}, stable=None))
    verify_source(tree, only=True)
    for folder, pattern, listing in [('src','*.c','src/sources.txt'),('include','*.h','cmake/public-headers.txt')]:
        actual={p.relative_to(tree/folder).as_posix() for p in (tree/folder).rglob(pattern)}
        check(actual==set((tree/listing).read_text().splitlines()), 'list mismatch '+folder)
    for name in (tree/'cmake/public-headers.txt').read_text().splitlines():
        check(digest(tree/'src'/name) == digest(tree/'include'/name), name)
    distribution.runtime(tree.resolve())
    return bool(present)


def verify_build_record(report, info, target, rev):
    name='lib/libis.lib' if target.endswith(('/msvc','/clang-cl')) else 'lib/libis.a'
    build=report['build']
    check(isinstance(report.get('scope'),str) and report['scope'].strip(),'missing trial environment')
    check(info['archive']==name and info['configuration']=='Release static' and
          info['bundled_dependencies']==[] and info['source']==info['package_revision']==rev and
          info['target']==target,'invalid C package identity')
    for key in ('archive','source','target','compiler','GMP','MPFR','configuration','sha256','bundled_dependencies'):
        check(info[key]==build[key],'C build mismatch: '+key)
    check(re.fullmatch(r'[a-f0-9]{64}',info['sha256']) and info['compiler'].strip()
          and all(re.fullmatch(r'\d+\.\d+\.\d+',info[k]) for k in ('GMP','MPFR')),
          'incomplete build metadata')


def c_record(work, target, rev):
    folder = work/'c'/target
    report = json.loads((folder/'report.json').read_bytes())
    kit = folder/'kit'
    check(report['target'] == target and report['source'] == rev and report['status'] == 'passed'
          and report['tests'] == {'share/libis/samples': 7, 'client': 2, 'regression': 17}
          and report['manifest'] == digest(folder/'SHA256SUMS'), 'invalid test report: '+target)
    verify(kit, folder/'SHA256SUMS')
    archive, = (kit/'dist').glob('*.zip')
    with ZipFile(archive) as z:
        info = json.loads(z.read('BUILD.json'))
    verify_build_record(report, info, target, rev)
    binary = kit/target/Path(info['archive']).name
    check(info['sha256']==digest(binary),'inconsistent build: '+target)
    row = dict(info, archive_sha256=digest(binary), zip_sha256=digest(archive),
               environment=report['scope'], status='passed',
               tests=dict(samples=7, client=2, regression=17))
    return row, binary, archive


def review_static(work, config, records):
    if config['phase'] != 'release' or not records:
        return False
    path = work/'static-review.json'
    check(path.is_file(), f'{path} missing. Review the C kits as described in SELECTION.md or use candidate for evaluation.')
    review = json.loads(path.read_bytes())
    expected = {}
    for target, (row, binary, archive) in records.items():
        check(row['redistribution']=='hold' and not row['bundled_dependencies']
              and row['source']==config['source'] and row['status']=='passed', target)
        expected[target] = dict(binary=digest(binary), kit=digest(archive),
                                license=row['license_manifest_sha256'])
    check(review == dict(source=config['source'], targets=expected,
                         scope='C static only', decision='reviewed', publication='HOLD'),
          'missing or stale static review')
    return True


def assemble_c(tree, records, targets, rev, reviewed=False):
    lib = tree/'lib'
    lib.mkdir(exist_ok=True)
    index = ['# C kits (local evaluation)', '', 'Package '+rev, '',
             '|Target|ZIP|Binary revision|Compiler|', '|---|---|---|---|']
    hashes, rows = {}, {}
    for name in sorted(targets):
        row, binary, archive = records[name]
        rows[name] = row
        raw, zipname = name+'/'+binary.name, 'dist/'+archive.name
        for rel, path in ((raw, binary), (zipname, archive)):
            dest = lib/rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, dest)
            hashes[rel] = digest(dest)
        if reviewed:
            rows[name] = pack.reviewed_zip(lib/zipname, row)
            hashes[zipname] = rows[name]['zip_sha256']
        index.append(f"|[{name}]({raw})|[ZIP]({zipname})|{rev[:8]}|{row['compiler']}|")
    if not targets:
        index.append('\nC binaries not supplied. Use [III](../cmake/distribution/MASTER.md).')
    from pack import package_indexes
    package_indexes(lib, index, release=json.loads((tree/META).read_bytes())['phase']=='release')
    if targets:
        (lib/'SHA256SUMS').write_bytes(''.join(f'{v}  {n}\n' for n,v in sorted(hashes.items())).encode())
        write(lib/'TESTS.json', dict(manifest_sha256=digest(lib/'SHA256SUMS'), targets=rows))


def assemble_mex(tree, work, config, records):
    for ext, names in config['mex'].items():
        release = config['stable']
        path = work/'mex'/f'libis-matlab-{release}-{ext}.zip'
        check(path.with_suffix('.sha256').read_text().strip() == digest(path)+'  '+path.name, path)
        if config['phase'] in ('candidate','release'):
            distribution.preflight(path, tree.resolve(), work/'replacement-reports')
        else:
            distribution.audit(path, tree.resolve())
        with ZipFile(path) as z:
            meta = json.loads(z.read('BUILD.json'))
            check((meta['release'], meta['extension']) == (release, ext)
                  and not any(meta.get(k) for k in ('preview', 'legacy_cpl_notice', 'local_only')), ext)
            check(sorted(r['target']+'/'+r['api'] for r in meta['binaries']) == sorted(names), ext)
            for r in meta['binaries']:
                c = records[r['target']][0]
                check(r['source'] == config['source'] and r['library_sha256'] == c['archive_sha256']
                      and all(r[k] == c[k] for k in ('GMP','MPFR')), r['file'])
                variant = 'universal' if '/universal2/' in r['target'] else r['target'].split('/')[-1]
                check(r['file'] == f"matlab/bin/{release}/{ext}/{variant}/{r['api']}/multi_mex.{ext}", r['file'])
                z.extract(r['file'], tree)
                write((tree/r['file']).parent/'libis-build.json',
                      dict(release=release, extension=ext, gateway=r['sha256'],
                           classHash=digest(tree/'matlab/@multi/multi.m')))
        dest = tree/'matlab/dist'
        dest.mkdir(parents=True, exist_ok=True)
        for item in (path, path.with_suffix('.sha256')):
            shutil.copyfile(item, dest/item.name)


def guide(tree, config, *, delivered=False):
    p = tree/'README.md'
    lib = tree/'lib/README.md'
    release = config['phase'] == 'release'
    templates=tree/'cmake/distribution'
    for suffix in ('', '.ja'):
        doc = tree/f'lib/README{suffix}.md'
        template = (templates/f'library{suffix}.template').read_text(encoding='utf-8')
        if release:
            template = template.replace(' · HOLD', '', 1)
        doc.write_bytes(template.replace('{{DEPENDENCIES}}',distribution.shared(doc)).replace(
            '{{INSTRUCTIONS}}',distribution.shared(doc,'instructions')).encode())
    import string
    body=(templates/'README.in').read_text(encoding='utf-8')
    template=string.Template(body[body.index('$INTRO'):])
    missing = omissions((templates/'targets.txt').read_text().splitlines(),config['c'],config['mex'])
    for doc in (p,tree/'README.ja.md'):
        ja=doc.name=='README.ja.md'
        def label(en,jp):
            return jp if ja else en
        marker = '<!-- LIBIS:SELECTION -->' if delivered else '<!-- LIBIS:DEV -->'
        intro,rest=doc.read_text(encoding='utf-8').split(marker)
        _,usage=rest.split('<!-- LIBIS:USAGE -->')
        rows=[label('Selected binaries','提供対象')+' · `'+config['source']+'`','']
        if config['c']:
            rows.append(label('[C kits]','[C ZIP 一覧]')+label('(lib/PACKAGES.md) · ','(lib/PACKAGES.ja.md) · ')+', '.join(sorted(config['c'])))
        else:
            rows.append(label('No prebuilt C libraries. Use route III.','C 静的版は未提供です。方式 III を使います。'))
            usage=re.sub(r'<!-- kits begin -->.*?<!-- kits end -->\n', '', usage, flags=re.S)
            usage=''.join(line for line in usage.splitlines(True)
                          if not line.startswith(('|I ','|II ','|Prebuilt C kit|','|C 静的版を使う|')))
        for ext,entries in sorted(config['mex'].items()):
            rows.append('|MEX '+config['stable']+' '+ext+'|'+', '.join(sorted(entries))+'|')
        if not config['mex']:
            rows.append(label('Build MEX locally from source.','MEX は手元の MATLAB で生成します。'))
        if missing:
            rows += ['', label('|Omitted|Status and reason|Tested|Alternative|','|未提供|状態・理由|検査実施|代替手順|'),'|---|---|---|---|']
            for name in sorted(missing):
                item=config['omissions'].get(name,dict(reason=label('Unrecorded','理由未記録'),tested=False))
                state=item.get('status','unknown')
                why=label(state,STATES.get(state,'状態未記録'))+' · '+label(item['reason'],item.get('reason_ja',item['reason']))
                route=label('Build MEX','MATLAB で生成') if name.split('/')[0] in PLATFORMS else 'III'
                rows.append(f"|{name}|{why}|{label('Yes','あり') if item['tested'] else label('No','なし')}|{route}|")
        output=template.substitute(INTRO=intro,USAGE=usage,STATE='Release' if release else config['phase']+' · D1 HOLD',
                HOLD='' if release else label('Local evaluation only.','ローカル検証専用。'),TABLE='\n'.join(rows))
        doc.write_bytes(output.replace('**Release** ', '**Release**').encode())
    for suffix in ('', '.ja'):
        doc = tree/f'matlab/README{suffix}.md'
        offer = ('MEX 未提供。手元で生成します。' if suffix else 'No MEX supplied. Build locally.')
        if config['mex']:
            offer = config['stable']+' '+', '.join(config['mex'])
        source_only = config['phase'] in ('candidate','release')
        rendered = distribution.render_guide(tree, suffix, offer,
                        source_only=source_only, local=not config['mex'])
        doc.write_bytes(rendered)
        if source_only:
            check(distribution.render_guide(tree, suffix, offer, source_only=True,
                    local=True) == rendered, f'Unstable source guide: {doc}')
        if release:
            doc.write_bytes(rendered.replace(b' HOLD', b' Release', 1))
        with doc.open('ab') as out:
            out.write(('\n' + ' · '.join(f'[{name}]({name}{suffix}.md)'
                        for name in ('BUILD', 'DISTRIBUTION', 'INSTALL')) + '\n').encode())
        for name,tokens in [
                ('README', ['master.py check','提供対象' if suffix else 'Selected binaries']),
                ('lib/README',['Universal']),
                ('matlab/README',['libis_setup','make(',f'BUILD{suffix}.md']),
                ('matlab/BUILD',['accept_gateway','package.py'])]:
            path = tree/(name+suffix+'.md')
            check(all(t in path.read_text(encoding='utf-8') for t in tokens),path)
        test = tree/f'test/README{suffix}.md'
        test.write_bytes(public_test_guide(test.read_text(encoding='utf-8'), delivered=delivered).encode())
    verify_guides(tree,config)
    links(tree)
    subprocess.run([sys.executable,'-B',tree/'test/docs/check.py'],check=True)
    subprocess.run([sys.executable,'-B',tree/'test/docs/license_guides.py'],check=True)
    for archive in list((tree/'lib/dist').glob('*.zip'))+list((tree/'matlab/dist').glob('*.zip')):
        with ZipFile(archive) as z:
            import posixpath
            names=set(z.namelist())
            for doc in names:
                if doc.endswith('.md'):
                    for ref in re.findall(r'\]\(([^)# ]+)',z.read(doc).decode()):
                        if ':' not in ref:
                            path=posixpath.normpath(posixpath.join(posixpath.dirname(doc),ref))
                            check(path in names or any(n.startswith(path+'/') for n in names),doc+' -> '+ref)



def verify_guides(tree, config):
    read=lambda name:(tree/name).read_text(encoding='utf-8')
    page=read('README.md')
    index=read('lib/PACKAGES.md')
    selected=set(config['c'])
    if config['phase']=='release':
        for suffix,title in [('', '# C kits'), ('.ja', '# C 静的版')]:
            check(read('lib/PACKAGES'+suffix+'.md').splitlines()[0]==title, 'evaluation index')
            for name in ('MASTER','INSTALL','README'):
                doc=read('cmake/distribution/'+name+suffix+'.md')
                check(not any(marker in doc for marker in (
                    '**Local evaluation only.', '**外部配布保留', '**外部配布は保留中',
                    '**External distribution on hold.')), 'evaluation guide '+name)
            check('git rev-parse HEAD' in read('README'+suffix+'.md') and
                  'cmake/distribution/selection.json' in read('README'+suffix+'.md'), 'revision guide')

    for doc,link,absent,routes in [
            (page,'[C kits]','No prebuilt C libraries.',('|I In place|','|II Copy|','|III Build|')),
            (read('README.ja.md'),'[C ZIP 一覧]','C 静的版は未提供',('|I 直接|','|II コピー|','|III ビルド|'))]:
        check('<!-- LIBIS:DEV -->' not in doc.split('<a id="step-1">')[0], 'development status leaked')
        check(('<!-- kits begin -->' in doc)==bool(selected), 'wrong method instructions')
        check('master.py verify --source' in doc and 'master.py check --files' in doc,
              'missing source or delivery checks')
        if config['phase']=='release':
            check('**Release**' in doc and 'D1 HOLD' not in doc, 'wrong release status')
        check((config['phase']=='release' or 'D1 HOLD' in doc) and config['source'] in doc,'missing candidate status')
        check((link in doc)==bool(selected),'wrong kit index link')
        check((absent in doc)==(not selected),'wrong C route')
        check(all((r in doc)==bool(selected) for r in routes[:2]) and routes[2] in doc,'inconsistent C routes')
    check(set(re.findall(r'^\|\[([^]]+)\]',index,re.M))==selected,'wrong package table')
    for target in read('cmake/distribution/targets.txt').splitlines():
        check((target in selected)==bool(list((tree/'lib'/target).glob('libis.*'))),
              'missing or unexpected C binary: '+target)
    if selected and all(t.startswith('macos/') for t in selected):
        for platform in ('windows', 'linux'):
            check(not (tree/'lib'/platform).exists(), 'unexpected foreign kit: '+platform)
        check(len(list((tree/'lib/dist').glob('*.zip'))) == len(selected),
              'unexpected number of macOS ZIPs')
    if not config['mex']:
        guide=read('matlab/README.md')
        check('Build MEX locally from source.' in page and 'No MEX supplied.' in guide and 'MEX 未提供' in read('matlab/README.ja.md')
              and 'Users build MEX files locally.' in guide and 'make(' in guide,
              'inconsistent MATLAB instructions')
    if config['phase'] in ('candidate','release'):
        check(all('<!-- kit section -->' not in read(name) for name in ('matlab/README.md','matlab/README.ja.md')),
              'prebuilt MEX startup in source guide')


def links(tree):
    for doc in tree.rglob('*.md'):
        for ref in re.findall(r'\]\(([^)# ]+)',doc.read_text(encoding='utf-8')):
            if ':' not in ref:
                check((doc.parent/ref).exists(),str(doc)+' -> '+ref)


def verify_kit_headers(archive, common, target):
    with ZipFile(archive) as z:
        names=[n for n in z.namelist() if n.startswith('include/') and not n.endswith('/')]
        check(sorted(names)==sorted(common) and all(z.read(n)==common[n] for n in common),
              'nonuniform headers: '+target)


def assemble(tree, config, work, *, registered=False):
    matlab_policy(config)
    rev = config['source']
    delivered = source_tree(tree, rev)
    write(tree/META, config)
    inputs={p.relative_to(tree).as_posix():digest(p) for d in ['src','include','cmake']
            for p in (tree/d).rglob('*') if p.is_file()}
    inputs['CMakeLists.txt']=digest(tree/'CMakeLists.txt')
    matlab_inputs(tree)  # Verify the originals before rendering the two guides.
    needed = set(config['c']) | {v.rsplit('/', 1)[0] for rows in config['mex'].values() for v in rows}
    records = {name:c_record(work, name, rev) for name in sorted(needed)}
    common={'include/'+n:(tree/'include'/n).read_bytes() for n in
            (tree/'cmake/public-headers.txt').read_text().splitlines()}
    for target,(_,_,archive) in records.items():
        verify_kit_headers(archive, common, target)
    if config['phase'] in ('candidate','release') and records:
        src = pack.source_files(rev)
        for target, (_, _, archive) in records.items():
            pack.preflight(archive, src, rev, target, work/'replacement-reports')
    reviewed = review_static(work, config, records)
    if registered:
        from register_static import repack
        check(config['phase'] in ('candidate','release') and not config['mex'] and records, 'need static candidate')
        with tempfile.TemporaryDirectory() as tmp:
            records = repack(ROOT, records, Path(tmp))
            assemble_c(tree, records, config['c'], rev, reviewed)
    else:
        assemble_c(tree, records, config['c'], rev, reviewed)
    assemble_mex(tree, work, config, records)
    evidence=[]
    for ext,entries in config['mex'].items():
        with ZipFile(work/'mex'/f"libis-matlab-{config['stable']}-{ext}.zip") as z:
            for r in json.loads(z.read('BUILD.json'))['binaries']:
                path=Path(r['file'])
                proof=json.loads((work/'evidence'/path.parent/'acceptance.json').read_bytes())
                stamp=json.loads((tree/path.parent/'libis-build.json').read_bytes())
                check(all(proof[k]==v for k,v in stamp.items()) and
                      all(proof[k]==r[k] for k in ('target','api','source')) and
                      proof['compiler'] and proof['created'] and proof['matlabVersion'] and
                      config['stable'] in proof['matlabVersion'], 'MEX evidence mismatch')
                from datetime import datetime,timezone
                confirmed=datetime.fromisoformat(config['confirmation']['checked_at'].replace('Z','+00:00'))
                created=datetime.strptime(proof['created'],'%Y-%m-%d %H:%M:%S %z')
                started=datetime.strptime(proof['started'],'%Y-%m-%d %H:%M:%S %z')
                check(confirmed<=started<=created<=datetime.now(timezone.utc),'confirmation must precede build')
                update=config['confirmation']['update']
                check((update=='Initial' and 'Update ' not in proof['matlabVersion']) or
                      re.search(re.escape(update)+r'\b',proof['matlabVersion']), 'MATLAB update mismatch')
                evidence.append(dict(proof,GMP=r['GMP'],MPFR=r['MPFR'],library=r['library_sha256']))
    if evidence:
        write(tree/'matlab/ACCEPTANCE.json',dict(confirmation=config['confirmation'],builds=evidence))
    guide(tree, config, delivered=delivered)
    from master import verify_delivery
    from delivery_policy import SOURCE_LIST
    # Only the two rendered README files change in the MATLAB input manifest.
    manifest = tree/SOURCE_LIST
    guides = {'matlab/README.md', 'matlab/README.ja.md'}
    rows = manifest.read_text(encoding='utf-8').splitlines()
    manifest.write_bytes(''.join((digest(tree/row[66:])+row[64:] if row[66:] in guides else row)
                                 +'\n' for row in rows).encode())
    inputs[SOURCE_LIST] = digest(manifest)
    write(tree/'INPUTS.json', inputs)
    if config['c']:
        write(tree/'lib/MASTER.json', dict(inventory(tree), **{'@available': sorted(config['c'])}))
        verified(tree)
    matlab_inputs(tree)
    files = snapshot(tree)
    check('DELIVERY.json' not in files, 'self-referencing delivery')
    write(tree/'DELIVERY.json',dict(schema=1,source=rev,files=files))
    verify_delivery(tree,config)
    verify_source(tree,only=not config['c'])


def snapshot(tree):
    from handoff import files
    return files(tree)


def audit(tree, config, work):
    with tempfile.TemporaryDirectory() as temp:
        reference = Path(temp)
        assemble(reference, config, work)
        expected, actual = snapshot(reference), snapshot(tree)
        bad = sorted(n for n in expected.keys() | actual.keys() if expected.get(n) != actual.get(n))
        check(not bad, 'unexpected, missing or changed: '+str(bad[:8]))
    return len(actual)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tree', type=Path)
    parser.add_argument('--plan', type=Path, default=ROOT/META)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--registered', action='store_true',
                        help='recreate ZIPs from accepted development archives and verified kit templates')
    args = parser.parse_args()
    plan = selection(json.loads(args.plan.read_bytes()))
    with staged(args.tree) as tree:
        assemble(tree, plan, args.work, registered=args.registered)
    print('Publication HOLD', plan['phase'], plan['source'])

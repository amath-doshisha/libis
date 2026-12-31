# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Validate a complete master checkout before configuration or copying."""
import argparse
import os
import re
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
from contextlib import contextmanager
import sys
from zipfile import ZipFile, BadZipFile
from selftest import diagnostic_workspace, retry_locked
from lgpl import FILES
from delivery_policy import (matlab_source_only, matlab_sources, check_runtime_coverage,
                             check_source_coverage)
from license_bundle import source_documents, verify_documents

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'test/package'))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    check(path.is_file() and not path.is_symlink(), str(path))
    return sha256(path.read_bytes()).hexdigest()


def ignored(name):
    return name in ('.DS_Store', 'Thumbs.db', 'desktop.ini') or name.startswith('.#')


def ignored_entry(path):
    if path.name != '.MATLABDriveTag':
        return ignored(path.name)
    try:
        entry = path.lstat()
        return (path.is_file() and not path.is_symlink() and entry.st_nlink == 1 and entry.st_size == 36
                and re.fullmatch(rb'[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}',
                                 path.read_bytes(), re.IGNORECASE) is not None)
    except FileNotFoundError:
        return True


def inventory(root):
    paths = [p for folder in ('src', 'include', 'cmake/msvc')
             for p in (root/folder).rglob('*') if not p.is_dir() and not ignored_entry(p)]
    paths.extend(root/name for name in ('CMakeLists.txt', 'cmake/Files.cmake',
                 'cmake/public-headers.txt', 'cmake/private-headers.txt', 'cmake/public-symbols.txt',
                 'cmake/Dependencies.cmake', 'cmake/distribution/targets.txt',
                 'lib/SHA256SUMS', 'lib/TESTS.json', 'LICENSE', 'NOTICE.md', 'NOTICE.ja.md', 'THIRD-PARTY.ja.md', 'THIRD-PARTY.md', 'cmake/libisConfig.cmake',
                 'cmake/libis.pc.in', 'samples/CMakeLists.txt', 'samples/examples.cmake',
                 'samples/README.md', 'samples/README.ja.md', 'test/package/verify_kit.py', 'test/package/master_checks.py',
                 'cmake/distribution/delivery_policy.py', 'cmake/distribution/matlab-sources.sha256',
                 'cmake/distribution/master.py', 'cmake/distribution/selftest.py', 'cmake/distribution/source-inputs.txt', 'cmake/distribution/routes.py',
                 'cmake/distribution/summary.py', 'cmake/distribution/client/kit.h.in', 'cmake/distribution/client/diagnose.c',
                 'cmake/distribution/handoff.py', 'cmake/distribution/Toolchain.cmake',
                 'cmake/distribution/client/main.c', 'cmake/distribution/client/check.cmake',
                 'cmake/distribution/example/CMakeLists.txt', 'cmake/distribution/MASTER.md', 'cmake/distribution/MASTER.ja.md'))
    paths.extend(root/'cmake/licenses'/name for name in FILES)
    paths.extend(root/'cmake'/name for name in ('legal.sha256', 'CheckLegal.cmake.in',
                 'distribution/lgpl.py', 'distribution/license_bundle.py'))
    paths.extend((root/'samples/c').glob('*.c'))
    return {p.relative_to(root).as_posix(): digest(p) for p in sorted(paths)}


def matlab_inputs(root, developer=True):
    listing=root/'cmake/distribution/matlab-inputs.txt'
    sections={'[user]':set(),'[developer]':set()}
    order=[]
    for line in listing.read_text(encoding='utf-8').splitlines():
        if line in sections:
            order.append(line)
            continue
        check(order and line and line not in set.union(*sections.values()) and
              (line.startswith(('matlab/','samples/matlab/','setup/')) or line == 'libis.m') and
              all(part not in ('','.','..') for part in line.split('/')) and
              '\\' not in line,'invalid MATLAB input list')
        sections[order[-1]].add(line)
    check(order==list(sections) and all(sections.values()),'invalid MATLAB sections')
    user=sections['[user]']
    dev=sections['[developer]']
    required={'matlab/make.m','matlab/multi_mex.c','matlab/README.md','matlab/README.ja.md','matlab/runtime.sha256',
              'matlab/tools/local_dependencies.py','matlab/tools/native_links.py','matlab/tools/macos_links.py'}
    inventory=matlab_sources(root)
    # Each entry has already been checked against its required manifest.
    check_runtime_coverage(root,inventory)
    check_source_coverage(root,inventory)
    required.add('libis.m')
    required.update(n for n in inventory if n.startswith('setup/'))
    check('libis.m' in inventory, 'missing libis.m checksum')
    check(required<=user and {'matlab/tools/package.py','matlab/BUILD.md','matlab/BUILD.ja.md'}<=dev,
          'incorrect MATLAB input roles')
    for name in sorted(user | (dev if developer else set())):
        path=root/name
        digest(path)
        check(path.stat().st_size>0,'empty MATLAB input: '+name)
    for name,expected in inventory.items():
        if not developer and name in dev:
            continue
        path=root/name
        digest(path)
        check(sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==expected,
              'changed MATLAB build input: '+name)


def verify_delivery(root,plan):
    from handoff import files
    record=json.loads((root/'DELIVERY.json').read_bytes())
    check(record['schema']==1 and record['source']==plan['source'],'distribution revision mismatch')
    expected=record['files']
    actual=files(root)
    check(plan.get('phase','candidate') in ('development','candidate','release'), 'invalid phase')
    if plan.get('phase', 'candidate') != 'development':
        check(plan['mex'] == {}, 'D1-4: MATLAB source only')
        matlab_source_only(actual, root)
    actual.pop('DELIVERY.json')
    problems=[k for k in sorted(expected.keys()|actual.keys()) if actual.get(k)!=expected.get(k)]
    check(not problems,'missing, extra or changed files: '+str(problems[:10]))
    allowed={f"matlab/dist/libis-matlab-{plan['stable']}-{ext}.{suffix}"
             for ext in plan['mex'] for suffix in ('zip','sha256')}
    check({n for n in actual if n.startswith('matlab/dist/')}==allowed,'unexpected MEX kit')
    for name in ('README.md','README.ja.md','lib/README.md','lib/README.ja.md','cmake/distribution/MASTER.md','cmake/distribution/MASTER.ja.md','NOTICE.md','NOTICE.ja.md','LICENSE'):
        check(name in actual and (root/name).stat().st_size,name)
    matlab_inputs(root)


def verify_headers(root):
    groups = []
    for kind in ('public','private'):
        listing=root/'cmake'/(kind+'-headers.txt')
        digest(listing)
        entries=listing.read_text(encoding='utf-8').splitlines()
        check(entries and all(re.fullmatch(r'[A-Za-z_]\w*\.h',n,re.ASCII) for n in entries),listing)
        groups.append(entries)
    public,internal=groups
    names=public+internal
    check(len(names)==len({n.casefold() for n in names}), 'duplicate header')
    src,inc=root/'src',root/'include'
    check(not src.is_symlink() and not inc.is_symlink(),'linked header directory')
    actual={p.relative_to(src).as_posix() for p in src.rglob('*')
            if p.suffix.lower()=='.h' and not p.name.startswith('.#')}
    check(actual==set(names),'unclassified or missing source header')
    check({p.name for p in inc.iterdir() if not ignored_entry(p)}==set(public),'unexpected or missing public entry')
    for name in internal:
        digest(src/name)
    for name in public:
        check(digest(src/name)==digest(inc/name),'header mismatch: '+name)
        for dep in re.findall(r'^\s*#\s*include\s*[<"]([^>"]+)',(src/name).read_text(encoding='utf8'),re.M):
            check(Path(dep).name not in internal,'private dependency: '+name)


def verify_source(root, *, only=False):
    """Check build inputs independently of any prebuilt inventory."""
    verify_headers(root)
    source_documents(lambda name: (root/name).read_bytes())
    for listing, parent in [('cmake/distribution/source-inputs.txt', root),
                            ('src/sources.txt', root/'src'), ('cmake/public-headers.txt', root/'src')]:
        entries = (root/listing).read_text(encoding='utf-8').splitlines()
        check(entries and len(entries) == len(set(entries)), 'invalid list: '+listing)
        for name in entries:
            check(re.fullmatch(r'[a-zA-Z0-9_./-]+', name) and not name.startswith('/')
                  and '..' not in Path(name).parts, name)
            digest(parent/name)
            check((parent/name).stat().st_size > 0, 'empty input: '+name)
    selection=root/'cmake/distribution/selection.json'
    receipt=root/'DELIVERY.json'
    manifest=root/'INPUTS.json'
    plan=json.loads(selection.read_bytes())
    if plan['source']!='HEAD' or receipt.exists() or manifest.exists():
        record=json.loads(receipt.read_bytes())
        check(record['schema']==1 and record['source']==plan['source']!='HEAD',
              'inconsistent distribution identity')
        check(record['files']['INPUTS.json']==digest(manifest),'changed build manifest')
        expected=json.loads((root/'INPUTS.json').read_bytes())
        check(expected and all(digest(root/n)==v for n,v in expected.items()),'source input mismatch')
    if only:
        lib=root/'lib'
        check(lib.is_dir() and not lib.is_symlink(), 'invalid lib directory')
        for path in lib.rglob('*'):
            check(not path.is_symlink(), 'unexpected link in lib')
            if path.is_dir() or ignored_entry(path):
                continue
            name=path.relative_to(lib).as_posix()
            if name in ('PACKAGES.md','PACKAGES.ja.md') and plan['source']!='HEAD':
                check(('C binaries not supplied.' if name=='PACKAGES.md' else 'C 静的版は未提供') in path.read_text(encoding='utf-8'),
                      'unexpected C kit in source-only tree')
            else:
                check(name in ('README.md','README.ja.md','legacy.mk'), 'unexpected C kit in source-only tree: '+name)


def coverage(known, declared, actual):
    selected = known if declared is None else declared
    check(isinstance(selected, list) and selected and len(set(known)) == len(known)
          and len(set(selected)) == len(selected) and set(selected) <= set(known)
          and set(selected) == set(actual), 'target coverage')
    return selected


def validate(root, declared=None):
    lib = root/'lib'
    targets = (root/'cmake/distribution/targets.txt').read_text().splitlines()
    records = json.loads((lib/'TESTS.json').read_bytes())['targets']
    targets = coverage(targets, declared, records)
    from verify_kit import verify
    plan = json.loads((root/'cmake/distribution/selection.json').read_bytes())
    reviewed = plan.get('phase') == 'release'
    if reviewed:
        check(plan['source'] != 'HEAD' and not plan['mex'] and
              set(records)==set(plan['c']), 'invalid release selection')
    verify(lib, lib/'SHA256SUMS', reviewed=reviewed)
    headers = (root/'cmake/public-headers.txt').read_text().splitlines()
    check(len(headers) == len(set(headers)) and set(headers) ==
          {p.name for p in (root/'include').iterdir() if not ignored_entry(p)}, 'public header set')
    for name in headers:
        check(digest(root/'src'/name) == digest(root/'include'/name), name)
    archives = {}
    for path in (lib/'dist').glob('*.zip'):
        with ZipFile(path) as z:
            info = json.loads(z.read('BUILD.json'))
            target = info['target']
            manifest = verify_documents((root/'cmake/legal.sha256').read_bytes(),
                lambda name: z.read('share/doc/libis/' + name))
            check(info.get('license_manifest_sha256') == manifest and
                  info.get('redistribution') == ('reviewed' if reviewed else 'hold') and
                  (not reviewed or info['source']==plan['source']==info['package_revision']), 'license metadata: ' + target)
            check(target in targets and target not in archives, 'unexpected target '+target)
            binary = lib/target/Path(info['archive']).name
            check(records[target]['archive_sha256'] == digest(binary), target)
            check({n for n in z.namelist() if n.startswith('include/')} ==
                  {'include/'+h for h in headers}, path)
            for h in headers:
                check(z.read('include/'+h) == (root/'include'/h).read_bytes(), h)
            archives[target] = binary
    check(set(archives) == set(targets) and set(archives.values()) ==
          {p for p in lib.rglob('*') if p.suffix.lower() in ('.a', '.lib')}, 'archive coverage')
    return archives


def registered(root):
    return (root/'lib/MASTER.json').is_file() and not (root/'DELIVERY.json').exists() and (
        json.loads((root/'cmake/distribution/selection.json').read_bytes())['source']=='HEAD')


def verified(root):
    if registered(root):
        from register_static import available
        verify_source(root)
        return available(root)
    expected = json.loads((root/'lib/MASTER.json').read_bytes())
    check(isinstance(expected, dict), 'invalid inventory')
    declared = expected.pop('@available', None)
    actual = inventory(root)
    changed = sorted(k for k in expected.keys() | actual.keys() if actual.get(k) != expected.get(k))
    check(not changed, f'配布台帳と不一致 / master inventory mismatch before configuration ({len(changed)}): '
          + ', '.join(changed[:5]))
    return validate(root, declared)


@contextmanager
def staged(destination):
    dest = destination.absolute()
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with diagnostic_workspace(parent=dest.parent) as tmp:
        stage = Path(tmp)/'new'
        stage.mkdir()
        yield stage

        def publish():
            if dest.exists() or dest.is_symlink():
                raise FileExistsError(dest)
            stage.rename(dest)

        retry_locked(publish)


def headers(folder):
    return {p.name: digest(p) for p in folder.iterdir() if not ignored_entry(p)}


def configuration(prefix):
    return {p.relative_to(prefix).as_posix():digest(p)
            for p in (prefix/'lib').rglob('*') if p.is_file() and p.suffix in ('.cmake','.pc')}


def dependencies(folder):
    values={}
    for line in (folder/'CMakeCache.txt').read_text(encoding='utf-8').splitlines():
        if re.match(r'^(GMP|MPFR)_(LIBRARY|INCLUDE_DIR):',line):
            key,path=line.split('=',1)
            if 'INCLUDE_DIR' in key:
                path=str(Path(path)/(key.split('_')[0].lower()+'.h'))
            values[path]=digest(Path(path).resolve())
    return values


def metadata(binary, prefix, target, source, compiler, build=None, record=None):
    starter(ROOT,prefix/'diagnostic')
    shutil.copyfile(ROOT/'cmake/distribution/selftest.py',prefix/'diagnostic/selftest.py')
    value = dict(target=target, source=source, compiler=compiler, binary=digest(binary),
                 headers=headers(prefix/'include'),configuration=configuration(prefix),
                 dependencies=dependencies(build) if build else {},
                 toolchain=(build/'toolchain.txt').read_text().splitlines() if build else [])
    value['versions']={k:record[k] for k in ('GMP','MPFR')} if record else {}
    if record:
        value['toolchain']=target.split('/')
    (prefix/'libis-info.json').write_text(json.dumps(value, indent=2), encoding='utf-8')


def install(root, target, dest):
    available = verified(root)
    check(target in available, 'No matching archive / 未提供: '+target+'; use III')
    binary = available[target]
    with staged(dest) as stage:
        (stage/'licenses').mkdir()
        for name, data in source_documents(lambda n: (root/n).read_bytes()).items():
            (stage/name).write_bytes(data)
        (stage/'include').mkdir()
        for name in headers(root/'include'):
            shutil.copyfile(root/'include'/name, stage/'include'/name)
        (stage/'lib').mkdir()
        copy = stage/'lib'/binary.name
        shutil.copyfile(binary, copy)
        check(digest(binary) == digest(copy) and headers(root/'include') == headers(stage/'include'),
              'copy verification failed')
        record = json.loads((root/'lib/TESTS.json').read_bytes())['targets'][target]
        metadata(copy, stage, target, record['source'], record['compiler'],record=record)
    print(dest.resolve())


def example(root, dest):
    with staged(dest) as stage:
        for item in ('Dependencies.cmake', 'distribution/client/main.c',
                     'distribution/client/check.cmake', 'distribution/example/CMakeLists.txt',
                     'distribution/Toolchain.cmake', 'distribution/client/diagnose.c',
                     'distribution/client/kit.h.in'):
            shutil.copyfile(root/'cmake'/item, stage/Path(item).name)


def direct_kind(path):
    with path.open('rb') as stream:
        head=stream.read(20)
    if head.startswith(b'!<arch>'):
        if os.name!='nt':
            return 'STATIC'
        for tool in ('llvm-nm','dumpbin','nm'):
            if shutil.which(tool):
                flags=['/NOLOGO','/LINKERMEMBER:1'] if tool=='dumpbin' else ['--defined-only','--extern-only']
                symbols=subprocess.check_output([tool,*flags,path],errors='replace',text=True)
                if re.search('(__imp_+|__IMPORT_DESCRIPTOR_)(lib)?(gmp|mpfr)',symbols):
                    return 'SHARED'
                if re.search('(__gmp[zqfn]?_|mpfr_)',symbols):
                    return 'STATIC'
    elif sys.platform=='darwin':
        types=subprocess.check_output(['otool','-arch','all','-hv',path],text=True)
        if ('DYLIB' in types)!=('OBJECT' in types):
            return 'SHARED' if 'DYLIB' in types else 'STATIC'
    elif head.startswith(b'\x7fELF') and head[16:18].hex() in ('0300','0003'):
        return 'SHARED'
    raise ValueError('Cannot identify library type: '+str(path))


def direct(target,inc,archive,src,out,flags=()):
    options={arg.split('=',1)[0][2:].split(':')[0]:arg.split('=',1)[1]
             for arg in flags if arg.startswith('-D') and '=' in arg}
    def option(name,default=None):
        return options.get(name,os.getenv(name,default))
    windows=target.endswith(('/msvc','/clang-cl'))
    compiler={'msvc':'cl','clang-cl':'clang-cl','appleclang':'/usr/bin/clang',
              'llvm':'clang','clang':'clang','ucrt64':'gcc','clang64':'clang',
              'gcc':'gcc-16'}[target.split('/')[-1]]
    cc=options.get('CMAKE_C_COMPILER',os.environ.get('CC',compiler))
    check(shutil.which(cc),'compiler unavailable: '+cc)
    args=[cc]
    macros={'msvc':'defined(_MSC_VER) && !defined(__clang__) && defined(_DLL)',
            'clang-cl':'defined(_MSC_VER) && defined(__clang__) && defined(_DLL)',
            'appleclang':'defined(__apple_build_version__)',
            'gcc':'defined(__GNUC__) && !defined(__clang__)',
            'llvm':'defined(__clang__) && !defined(__apple_build_version__)',
            'clang':'defined(__clang__) && defined(__GLIBC__)',
            'ucrt64':'defined(__MINGW64__) && !defined(__clang__)',
            'clang64':'defined(__MINGW64__) && defined(__clang__)'}
    osname,cpu,kind=target.split('/')
    if kind in ('ucrt64','clang64'):
        check('/'+kind+'/' in Path(shutil.which(cc)).as_posix().lower(),'wrong MSYS2 environment')
    arch={'arm64':'defined(__aarch64__)','aarch64':'defined(__aarch64__)',
          'universal2':'defined(__aarch64__) || defined(__x86_64__)',
          'x64':'defined(__x86_64__) || defined(_M_X64)','x86_64':'defined(__x86_64__)'}[cpu]
    system={'macos':'__APPLE__','windows':'_WIN32','linux':'__linux__'}[osname]
    code=('#include <features.h>\n' if osname=='linux' else '')+f'''#if !defined({system}) || !({arch}) || !({macros[kind]})
#error Selected libis target does not match compiler or ABI
#endif
typedef char ptr64[sizeof(void*)==8?1:-1];
'''
    with diagnostic_workspace() as tmp:
        f=Path(tmp)/'abi.c'
        f.write_text(code)
        probe=['/MD','/Zs'] if windows else ['-fsyntax-only']
        if cpu=='universal2':
            probe+=['-arch','arm64','-arch','x86_64']
        subprocess.run([cc,*probe,f],cwd=tmp,check=True)
    mode=option('LIBIS_DEPENDENCY_LINKAGE','AUTO')
    check(mode in ('AUTO','SHARED','STATIC'),'invalid linkage')
    dep=Path(option('VCPKG_INSTALLED_DIR') or str(Path(option('VCPKG_ROOT',''))/'installed'))/option('VCPKG_TARGET_TRIPLET','x64-windows')
    include='/I' if windows else '-I'
    args+=['/std:c11','/MD','/utf-8'] if windows else ['-std=c11']
    args.append(include+str(inc))
    if cpu=='universal2':
        args+=['-arch','arm64','-arch','x86_64']
    libraries=[]
    for name in ('mpfr','gmp'):
        key=name.upper()
        root=option(key+'_ROOT',dep if windows else None)
        explicit=option(key+'_LIBRARY')
        dirs=['lib','lib64']
        if target.startswith('linux/'):
            dirs.insert(0,'lib/'+cpu+'-linux-gnu')
        headers=option(key+'_INCLUDE_DIR')
        if root:
            root=Path(root).resolve()
            headers=headers or next((root/sub for sub in ['include','include/'+cpu+'-linux-gnu']
                                     if (root/sub/(name+'.h')).is_file()),None)
            check(headers,'missing '+key+' headers under '+str(root))
        if headers:
            args.append(include+str(headers))
        if not root and not explicit and mode!='AUTO' and shutil.which('pkg-config'):
            query=subprocess.run(['pkg-config','--variable=prefix',name],capture_output=True,text=True)
            if query.returncode==0 and query.stdout.strip():
                root=Path(query.stdout.strip())
                if not headers:
                    args.append(include+str(root/'include'))
        if not root and not explicit and mode=='AUTO':
            libraries.append('-l'+name)
            continue
        names=[name+'.lib','lib'+name+'.lib'] if windows else [
            'lib'+name+ext for ext in ('.dylib','.so','.dll.a','.a')]
        candidates=[Path(explicit).absolute()] if explicit else [
            root/sub/f for f in names for sub in dirs if root and (root/sub/f).is_file()]
        for path in candidates:
            kind=direct_kind(path)
            if mode in ('AUTO',kind):
                print(key,kind,path)
                libraries.append(path)
                break
        else:
            raise ValueError(f'Set -D{key}_LIBRARY to a {mode} library or specify {key}_ROOT')
    if windows:
        args += [src,archive,'/Fe:my_program.exe','/link',*libraries]
    else:
        args += [src,archive,*libraries,'-lm','-o','my_program']
    print(subprocess.list2cmdline(list(map(str,args))),flush=True)
    try:
        subprocess.run(args,cwd=out,check=True)
    except subprocess.CalledProcessError as error:
        if osname == 'macos':
            raise ValueError('Direct build failed. Check compiler output and pass '
                             '--cmake-arg=-DGMP_ROOT=<prefix> and '
                             '--cmake-arg=-DMPFR_ROOT=<prefix> for this CPU.') from error
        raise
    exe=out/('my_program.exe' if os.name=='nt' else 'my_program')
    if os.name=='nt':
        windows_dlls(exe)
    value=subprocess.check_output([exe],cwd=out,text=True).strip()
    check(value=='difference = 1',value)
    print(value)


def starter(root, dest):
    example(root,dest)
    for name in ('complex_square','interval','matrix_product'):
        shutil.copyfile(root/('samples/c/'+name+'.c'),dest/(name+'.c'))
    with (dest/'CMakeLists.txt').open('a') as f:
        f.write('''
foreach(sample complex_square interval matrix_product)
  add_executable(${sample} ${sample}.c)
  target_link_libraries(${sample} PRIVATE libis::libis)
  add_test(NAME ${sample} COMMAND ${sample})
endforeach()
''')
    commands = '''# My project

[日本語版](README.ja.md)

Edit main.c. Build from this folder with a new build directory.

```sh
cmake -S . -B build -DLIBIS_PREFIX=/absolute/path/to/III -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release -V
```

For I or II replace LIBIS_PREFIX with -DLIBIS_ARCHIVE=/path/to/archive -DLIBIS_INCLUDE=/path/to/include.
Expect difference = 1 and five passing tests. See complex_square.c, interval.c and matrix_product.c for allocation and cleanup.
'''
    (dest/'README.md').write_text(commands,encoding='utf-8')
    block = commands.split('```sh',1)[1].split('```',1)[0]
    (dest/'README.ja.md').write_text(
        '# 自作プロジェクト\n\n[English](README.md)\n\nmain.c を編集し、新しいビルド先で実行します。\n\n'
        + '```sh'+block+'```\n\n方式 I・II は LIBIS_PREFIX を -DLIBIS_ARCHIVE=/path/to/archive '
        '-DLIBIS_INCLUDE=/path/to/include に置き換えます。difference = 1 と5件の成功を確認します。'
        '確保と解放は complex_square.c、interval.c、matrix_product.c を参照してください。\n',encoding='utf-8')


def report_source():
    print('III: Build from source / ソースからビルド')
    print('III: source inputs OK / ソース構成確認済み')
    print('Prebuilt C static libraries: not checked (I/II only)')
    print('同梱の C 静的ライブラリは方式 I・II でのみ検査します。')


def detect(flags, source=False):
    with diagnostic_workspace() as tmp:
        path = Path(tmp)
        (path/'CMakeLists.txt').write_text('cmake_minimum_required(VERSION 3.21)\n'
                                         'project(probe C)\ninclude(Toolchain.cmake)\n')
        shutil.copyfile(ROOT/'cmake/distribution/Toolchain.cmake', path/'Toolchain.cmake')
        subprocess.run(['cmake', '-S', path, '-B', path/'b', *flags], check=True)
        target, compiler, arch, system = (path/'b/toolchain.txt').read_text().splitlines()
        print(system, arch, compiler)
        verify_source(ROOT)
        if source:
            report_source()
            return
        if (ROOT/'lib/MASTER.json').is_file():
            available = verified(ROOT)
        else:
            verify_source(ROOT, only=True)
            available = {}
        if target in available:
            print('I: in place / 直接利用, II: copy / 専用先にコピー:', target)
            print('III: rebuild / 自分でビルドする場合')
        else:
            print('III: build from source / 未提供のため方式 III')


def doctor(prefix):
    info = json.loads((prefix/'libis-info.json').read_bytes())
    archives = [p for p in (prefix/'lib').iterdir() if p.name in ('libis.lib', 'libis.a')]
    check(len(archives) == 1 and digest(archives[0]) == info['binary'], 'archive mismatch')
    check(headers(prefix/'include') == info['headers'], 'header mismatch')
    route = 'III' if info['target'] == 'source' else 'II'
    check(configuration(prefix)==info.get('configuration'),'changed CMake/pkg-config files or old prefix')
    for path,expected in info['dependencies'].items():
        check(Path(path).is_file(),'dependency moved or missing: '+path+'; rerun diagnostic/selftest.py with the new roots')
        check(digest(Path(path).resolve())==expected,'dependency updated: '+path+'; verify ABI and relink')
    if route == 'III':
        digest(prefix/'lib/cmake/libis/libisConfig.cmake')
    print('Build dependencies',info.get('versions'),info.get('toolchain'))
    print(route, prefix.resolve(), info['source'], info['compiler'], info['binary'])


def windows_dlls(exe):
    check(os.name == 'nt' and exe.is_file(), 'run dlls on a Windows executable')
    tool = shutil.which('dumpbin') or shutil.which('llvm-objdump') or shutil.which('objdump')
    check(tool, 'install dumpbin or objdump')
    flag = '/dependents' if 'dumpbin' in Path(tool).stem.lower() else '-p'
    pending, seen = [exe.resolve()], set()
    folders = [exe.resolve().parent, Path(os.environ['SystemRoot'])/'System32']
    folders += [Path(d) for d in os.get_exec_path() if d]
    while pending:
        current = pending.pop()
        output = subprocess.check_output([tool, flag, current]).decode(errors='replace')
        names = re.findall(r'(?im)^\s*(?:DLL Name:\s*)?([\w.+-]+[.]dll)\s*$', output)
        check(names or current != exe.resolve(), 'cannot read imports')
        for name in names:
            key = name.lower()
            if key in seen or key.startswith(('api-ms-', 'ext-ms-')):
                continue
            seen.add(key)
            hits = [d/name for d in folders if (d/name).is_file()]
            check(hits, 'missing DLL (check PATH): '+name)
            print(name, '=>', hits[0], 'alternates:', *hits[1:])
            if hits[0].parent != folders[1]:
                pending.append(hits[0])


def source_id(root):
    parts = {p.relative_to(root).as_posix(): digest(p) for p in (root/'src').rglob('*')
             if p.is_file() and not ignored_entry(p)}
    return 'src-sha256-'+sha256(json.dumps(parts, sort_keys=True).encode()).hexdigest()


def build_source(root, build, dest, flags):
    verify_source(root)
    if (root/'DELIVERY.json').exists():
        check((root/'INPUTS.json').is_file(),'missing input manifest')
    with staged(dest) as stage:
        build.mkdir(parents=True, exist_ok=False)
        subprocess.run(['cmake', '-S', root, '-B', build,
                        '-DCMAKE_PROJECT_INCLUDE='+(ROOT/'cmake/distribution/Toolchain.cmake').as_posix(),
                        *flags, '-DCMAKE_BUILD_TYPE=Release',
                        '-DBUILD_SHARED_LIBS=OFF', '-DBUILD_TESTING=OFF',
                        '-DCMAKE_INSTALL_LIBDIR=lib', '-DCMAKE_INSTALL_INCLUDEDIR=include'], check=True)
        subprocess.run(['cmake', '--build', build, '--config', 'Release', '--parallel', '4',
                        '--target', 'libis'], check=True)
        subprocess.run(['cmake', '--install', build, '--config', 'Release',
                        '--prefix', stage], check=True)
        binary, = [p for p in (stage/'lib').iterdir() if p.name in ('libis.lib', 'libis.a')]
        expected = {name: digest(root/'src'/name) for name in
                    (root/'cmake/public-headers.txt').read_text().splitlines()}
        check(headers(stage/'include') == expected and binary.stat().st_size and
              (stage/'lib/cmake/libis/libisTargets-release.cmake').is_file(), 'install mismatch')
        compiler = (build/'toolchain.txt').read_text().splitlines()[1]
        metadata(binary, stage, 'source', source_id(root), compiler, build)
        info=stage/'libis-info.json'
        data=json.loads(info.read_bytes())
        receipt=root/'DELIVERY.json'
        revision=json.loads(receipt.read_bytes())['source'] if receipt.exists() else None
        if not revision and (root/'.git').exists() and shutil.which('git'):
            result=subprocess.run(['git','rev-parse','HEAD'],cwd=root,capture_output=True,text=True)
            if not result.returncode:
                revision=result.stdout.strip()
        data.update(revision=revision,cmake_cache_sha256=digest(build/'CMakeCache.txt'),
                    flags_sha256=sha256(json.dumps(list(map(str,flags))).encode()).hexdigest(),
                    cmake_inputs={str(p.relative_to(root)):digest(p) for p in
                        [root/'CMakeLists.txt',*(root/'cmake').rglob('*.cmake')]})
        info.write_text(json.dumps(data,indent=2),encoding='utf-8')
        cross=any('set(CMAKE_CROSSCOMPILING "TRUE")' in f.read_text()
                  for f in (build/'CMakeFiles').glob('*/CMakeSystem.cmake'))
        if cross:
            data['runtime_status']='cross: not executed'
        else:
            output=build/'dependency-record.json'
            extra=[f for f in flags if not f.startswith('-DCMAKE_PROJECT_INCLUDE=')]
            subprocess.run([sys.executable,'-B',stage/'diagnostic/selftest.py',*extra],
                           env=dict(os.environ,LIBIS_CAPTURE=str(output)),check=True)
            data['providers']=json.loads(output.read_bytes())
            data['versions']={k:v['header'] for k,v in data['providers'].items()}
            data['runtime_status']='verified'
        info.write_text(json.dumps(data,indent=2),encoding='utf-8')


def matlab_options(flags):
    options={}
    allowed={'GMP_ROOT','MPFR_ROOT','CMAKE_C_COMPILER','CMAKE_TOOLCHAIN_FILE','VCPKG_TARGET_TRIPLET'}
    for arg in flags:
        if arg.startswith('-G'):
            key,value='Generator',arg[2:].strip()
        elif arg.startswith('-D') and '=' in arg:
            key,value=arg[2:].split('=',1)
            key=key.split(':')[0]
            check(key in allowed,'unsupported MATLAB option: '+key)
        else:
            raise ValueError('use -Gname or -Dkey=value for MATLAB')
        check(value and key not in options,'empty or duplicate MATLAB option: '+key)
        options[key]=value
    return options


def mex_status(plan):
    targets = plan.get('mex') or {}
    if not targets:
        return 'MEX: not supplied; build from source. See matlab/README.md for instructions.'
    stable = plan.get('stable')
    label = f'MEX {stable}' if stable else 'MEX'
    return f"{label}: {', '.join(targets)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    start=sub.add_parser('check')
    group=start.add_mutually_exclusive_group()
    for option in ('files','c','matlab'):
        group.add_argument('--'+option,action='store_true')
    start.add_argument('--matlab-bin',default='matlab')
    start.add_argument('--receipt',type=Path)
    start.add_argument('--cmake-arg',action='append',default=[])
    verify = sub.add_parser('verify')
    verify.add_argument('--receipt', type=Path)
    mode = verify.add_mutually_exclusive_group()
    mode.add_argument('--build-inputs',action='store_true')
    mode.add_argument('--source', action='store_true', help='check III inputs only')
    mode.add_argument('--source-only', action='store_true', help='also require no C kits')
    sub.add_parser('inventory').add_argument('--available', nargs='+')
    copy = sub.add_parser('copy')
    copy.add_argument('target')
    copy.add_argument('destination', type=Path)
    sub.add_parser('starter').add_argument('destination',type=Path)
    sub.add_parser('example').add_argument('destination', type=Path)
    link=sub.add_parser('direct')
    link.add_argument('target')
    link.add_argument('destination',type=Path)
    link.add_argument('--cmake-arg',action='append',default=[])
    link.add_argument('--prefix',type=Path)
    build = sub.add_parser('build')
    build.add_argument('destination', type=Path)
    detect_cmd = sub.add_parser('detect')
    detect_cmd.add_argument('--source', action='store_true')
    for cmd in (build, detect_cmd):
        cmd.add_argument('--cmake-arg', action='append', default=[])
    sub.add_parser('doctor').add_argument('prefix', type=Path)
    sub.add_parser('dlls').add_argument('exe', type=Path)
    args = parser.parse_args()
    if args.action == 'check':
        if args.receipt:
            from handoff import files
            record=json.loads(args.receipt.read_bytes())
            check(record['files']==files(ROOT),'receipt mismatch')
            print('Commit',record['commit'])
        import platform
        print(platform.system(),platform.machine())
        selection=ROOT/'cmake/distribution/selection.json'
        plan=json.loads(selection.read_bytes()) if selection.exists() else {}
        dev=plan.get('source')=='HEAD'
        if not args.c and not args.matlab:
            if dev:
                check(not (ROOT/'DELIVERY.json').exists() and not (ROOT/'INPUTS.json').exists(),'invalid checkout mode')
                print('Development checkout: no delivery inventory')
            else:
                verify_delivery(ROOT,plan)
                print('Distribution inventory OK', 'external receipt matched' if args.receipt else 'internal comparison only')
                subprocess.run([sys.executable,'-B',ROOT/'test/docs/license_guides.py'],check=True)
                print('Documentation OK')
        if not args.c:
            matlab_inputs(ROOT,developer=not args.matlab)
            print('MATLAB build inputs OK')
        if args.matlab and not plan.get('mex'):
            verify_source(ROOT)
        if not args.matlab:
            verify_source(ROOT,only=not plan.get('c') and not (dev and registered(ROOT)))
            if dev and registered(ROOT):
                from register_static import inspect
                states, _, _ = inspect(ROOT)
                for name, state in states.items():
                    print(state, name)
                check('STALE' not in states.values(),
                      'STALE C kit: do not use outdated archives. For III run '
                      'python3 -B cmake/distribution/master.py verify --source. '
                      '旧静的版の利用を停止し、方式 III の入力を確認してください。')
        if not dev and not args.matlab:
            check((ROOT/'INPUTS.json').is_file(),'missing INPUTS.json')
            if plan.get('c'):
                check(sorted(verified(ROOT))==sorted(plan['c']),'C selection mismatch')
        if not args.matlab:
            print('Source',plan.get('source'),'III: source inputs OK')
        print('MATLAB',shutil.which('matlab') or 'not on PATH; open MATLAB separately')
        if not args.files:
            print(mex_status(plan))
        if not dev and not args.c:
            sys.path.insert(0,str(ROOT/'matlab/tools'))
            from distribution import runtime
            runtime(ROOT.resolve())
            expected=set()
            for ext,entries in plan['mex'].items():
                archive=ROOT/'matlab/dist'/f"libis-matlab-{plan['stable']}-{ext}.zip"
                check(archive.with_suffix('.sha256').read_text().strip()==digest(archive)+'  '+archive.name,
                      'MEX ZIP mismatch')
                with ZipFile(archive) as z:
                    metadata=json.loads(z.read('BUILD.json'))
                    check(sorted(entries)==sorted(r['target']+'/'+r['api'] for r in metadata['binaries'])
                          and metadata['extension']==ext and metadata['release']==plan['stable'],'wrong MEX ZIP')
                    for r in metadata['binaries']:
                        f=ROOT/r['file']
                        expected.add(f)
                        stamp=json.loads((f.parent/'libis-build.json').read_bytes())
                        check(stamp['gateway']==digest(f)==r['sha256']==sha256(z.read(r['file'])).hexdigest()
                              and stamp['classHash']==digest(ROOT/'matlab/@multi/multi.m')
                              and stamp['extension']==ext and stamp['release']==plan['stable']
                              and r['source']==plan['source'],'wrong MEX identity')
            check(expected==set((ROOT/'matlab/bin').rglob('multi_mex.*')),'unexpected or missing MEX')
        if args.files:
            print('C headers and sources: OK')
            c_status = 'registered' if dev and registered(ROOT) else 'not supplied'
            if not dev and plan['c']:
                c_status = 'verified'
            print('C static libraries:', c_status)
            print(mex_status(plan))
            print('DEVELOPMENT INPUTS OK' if dev else 'FILES OK (no environment checks)')
            return
        if args.matlab:
            if not plan.get('mex'):
                exe=shutil.which(args.matlab_bin)
                if not exe:
                    print('MATLAB unavailable: build environment not tested. Specify --matlab-bin')
                    sys.exit(2)
                options=matlab_options(args.cmake_arg)
                code=("addpath(fullfile(getenv('LIBIS_ROOT'),'matlab','bin'));"
                      "libis_build_check(jsondecode(getenv('LIBIS_OPTIONS')))")
                subprocess.run([exe,'-batch',code],check=True,env=dict(os.environ,
                               LIBIS_ROOT=str(ROOT),LIBIS_OPTIONS=json.dumps(options)))
                sys.exit(3)
            exe=shutil.which(args.matlab_bin)
            if not exe:
                print('MATLAB not found; specify --matlab-bin')
                sys.exit(2)
            code=("disp(['LIBIS_PLATFORM R' version('-release') ' ' mexext]);")
            result=subprocess.check_output([exe,'-batch',code],text=True)
            match=re.search(r'LIBIS_PLATFORM (R[0-9]{4}[ab]) (mex\w+)',result)
            check(match,'MATLAB release probe failed')
            if match[1]!=plan['stable'] or match[2] not in plan['mex']:
                verify_source(ROOT)
                print('No matching MEX; see matlab/README.md')
                sys.exit(3)
            subprocess.run([exe,'-batch',"addpath(fullfile(getenv('LIBIS_ROOT'),'matlab','bin'));libis_setup;libis_doctor;libis_unsetup"],env=dict(os.environ,LIBIS_ROOT=str(ROOT)),check=True)
            return
        if not shutil.which('cmake'):
            print('Install CMake 3.21+ for environment detection and III. See cmake/distribution/MASTER.md')
            sys.exit(2)
        detect(args.cmake_arg,dev and not registered(ROOT))
        with diagnostic_workspace() as tmp:
            folder=Path(tmp)
            (folder/'CMakeLists.txt').write_text('''cmake_minimum_required(VERSION 3.21)
project(check_libis C)
include(Dependencies.cmake)
add_executable(probe probe.c)
target_link_libraries(probe PRIVATE libis::MPFR libis::GMP)
''')
            shutil.copyfile(ROOT/'cmake/Dependencies.cmake',folder/'Dependencies.cmake')
            (folder/'probe.c').write_text('#include <stdio.h>\n#include <gmp.h>\n#include <mpfr.h>\nint main(void){printf("GMP %s MPFR %s\\n",gmp_version,mpfr_get_version());return 0;}')
            subprocess.run(['cmake','-S',folder,'-B',folder/'build',*args.cmake_arg],check=True)
            subprocess.run(['cmake','--build',folder/'build','--config','Release'],check=True)
            exe='probe.exe' if os.name=='nt' else 'probe'
            subprocess.run([next((folder/'build').rglob(exe))],check=True)
        return
    if args.action == 'direct':
        if args.prefix:
            base=args.prefix.resolve()
            doctor(base)
            info=json.loads((base/'libis-info.json').read_bytes())
            check(info['target']==args.target,'wrong installation')
            binary,=[f for f in (base/'lib').iterdir() if f.name in ('libis.a','libis.lib')]
        else:
            base=ROOT
            binary=verified(ROOT)[args.target]
        with staged(args.destination) as out:
            direct(args.target,base/'include',binary,ROOT/'cmake/distribution/client/main.c',out.resolve(),args.cmake_arg)
        return
    if args.action == 'doctor':
        return doctor(args.prefix)
    if args.action == 'dlls':
        return windows_dlls(args.exe)
    if args.action == 'inventory':
        check(not registered(ROOT), 'use register_static.py for development kits')
        validate(ROOT, args.available)
        data = inventory(ROOT)
        if args.available:
            data['@available'] = sorted(args.available)
        (ROOT/'lib/MASTER.json').write_bytes((json.dumps(data, indent=2)+'\n').encode())
    elif args.action == 'starter':
        starter(ROOT,args.destination)
    elif args.action == 'example':
        example(ROOT, args.destination)
    elif args.action == 'copy':
        install(ROOT, args.target, args.destination)
    elif args.action == 'build':
        with diagnostic_workspace() as tmp:
            build_source(ROOT, Path(tmp)/'build', args.destination, args.cmake_arg)
    elif args.action == 'detect':
        detect(args.cmake_arg, args.source)
    else:
        if args.receipt:
            from handoff import files
            record = json.loads(args.receipt.read_bytes())
            check(record['files'] == files(ROOT), 'receipt mismatch')
            print('Matching distribution commit:', record['commit'])
        if args.build_inputs:
            verify_source(ROOT)
            matlab_inputs(ROOT,developer=False)
            sys.path.insert(0,str(ROOT/"matlab/tools"))
            from distribution import runtime
            runtime(ROOT)
            receipt=ROOT/'DELIVERY.json'
            if receipt.exists() or (ROOT/'INPUTS.json').exists():
                rows=json.loads(receipt.read_bytes())['files']
                for name in ('INPUTS.json','matlab/make.m','matlab/multi_mex.c','matlab/runtime.sha256',
                             'matlab/tools/macos_links.py','matlab/tools/native_links.py',
                             'matlab/tools/local_dependencies.py'):
                    check(digest(ROOT/name)==rows[name],'changed build input: '+name)
            print('MATLAB build inputs OK')
            return
        if args.source or args.source_only:
            verify_source(ROOT, only=args.source_only)
            report_source()
        else:
            print('I / II verified:', ', '.join(sorted(verified(ROOT))))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, BadZipFile, TypeError, subprocess.CalledProcessError) as error:
        sys.exit(f'libis: {error}\n版・取得内容・出力先を確認。台帳を再作成せず、'
                 'ソース利用時は信頼できる一式で verify --source → III。\n'
                 'Check revision, download and destination. Do not regenerate the inventory. '
                 'For III use a trusted source tree and verify --source.')

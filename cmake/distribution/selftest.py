# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Run the installed examples in a fresh build without the original distribution."""
import json
import os
from hashlib import sha256
import re
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path


def retry_locked(operation):
    """Wait for Windows to release a just-exited binary, bounded to 87 s."""
    for attempt in range(49):
        try:
            return operation()
        except PermissionError as error:
            if getattr(error, 'winerror', None) not in (5, 32) or attempt == 48:
                raise
            time.sleep(min(0.05 * 2**attempt, 2.0))


@contextmanager
def diagnostic_workspace(*, parent=None):
    work = tempfile.TemporaryDirectory(dir=parent)
    try:
        yield work.name
    finally:
        retry_locked(work.cleanup)


def main():
    project=Path(__file__).resolve().parent
    prefix=project.parent
    info=json.loads((prefix/'libis-info.json').read_bytes())
    binary,=[p for p in (prefix/'lib').iterdir() if p.name in ('libis.a','libis.lib')]
    def checksum(path):
        if path.is_symlink() or not path.is_file():
            raise SystemExit('Missing or linked input: '+str(path))
        return sha256(path.read_bytes()).hexdigest()
    if checksum(binary)!=info['binary']:
        raise SystemExit('archive mismatch')
    if {p.name:checksum(p) for p in (prefix/'include').iterdir() if p.suffix=='.h'}!=info['headers']:
        raise SystemExit('header mismatch')
    config={p.relative_to(prefix).as_posix():checksum(p) for p in (prefix/'lib').rglob('*')
            if p.suffix in ('.cmake','.pc')}
    if config!=info['configuration']:
        raise SystemExit('installed configuration mismatch')
    flags=['-DLIBIS_PREFIX='+str(prefix)] if info['target']=='source' else [
        '-DLIBIS_ARCHIVE='+str(binary),'-DLIBIS_INCLUDE='+str(prefix/'include')]
    with diagnostic_workspace() as tmp:
        subprocess.run(['cmake','-S',project,'-B',tmp,*sys.argv[1:],*flags,'-DCMAKE_BUILD_TYPE=Release'],check=True)
        now=(Path(tmp)/'toolchain.txt').read_text().splitlines()
        if info['target']=='source' and now!=info['toolchain']:
            raise SystemExit('toolchain mismatch: '+str(now))
        subprocess.run(['cmake','--build',tmp,'--config','Release'],check=True)
        result=subprocess.run(['ctest','--test-dir',tmp,'-C','Release','-V','--no-tests=error'],
                              text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(result.stdout)
        result.check_returncode()
        providers={}
        for name in ('GMP','MPFR'):
            version=info['versions'].get(name)
            match=re.search(name+r' header (\S+) runtime (\S+)',result.stdout)
            if not match or match[1]!=match[2] or (version and match[1]!=version):
                raise SystemExit(name+' header/runtime or version change from '+str(version)+'; verify ABI and rebuild before use')
            link=re.search(name+r' header .*? link (.+)',result.stdout)
            loaded=re.search(name+r' provider (.+)',result.stdout)
            if not link or not loaded:
                raise SystemExit('Provider evidence missing: '+name)
            providers[name]=dict(header=match[1],runtime=match[2],library=link[1],
                                 loaded=loaded[1],linkage='static' if loaded[1]=='embedded' else 'shared')
            previous=info.get('providers',{}).get(name)
            current=providers[name]
            for field in ('library','loaded'):
                if current[field]!='embedded':
                    current[field+'_sha256']=checksum(Path(current[field]).resolve())
            if not previous:
                print(name,'baseline not recorded')
            elif any(current.get(k)!=previous.get(k) for k in ('linkage','loaded_sha256','library_sha256')):
                raise SystemExit(name+' provider changed or baseline missing; verify ABI and relink')
            else:
                print(name,'unchanged' if current==previous else 'moved, identical bytes')
        if os.getenv('LIBIS_CAPTURE'):
            with Path(os.environ['LIBIS_CAPTURE']).open('x') as out:
                json.dump(providers,out)
        print('PASS',info['source'],info['compiler'],info['target'])

if __name__=='__main__':
    main()

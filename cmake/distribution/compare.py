# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Preview a master update or compare a committed local tree. Never modify Git."""
import argparse
import json
import io
from zipfile import ZipFile
from hashlib import sha256
from pathlib import Path
import candidate as c
from handoff import receipt, history

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tree',type=Path)
    p.add_argument('--plan',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--revision',default='master')
    p.add_argument('--receipt',type=Path)
    a=p.parse_args()
    plan=c.selection(json.loads(a.plan.read_bytes()))
    c.audit(a.tree,plan,a.work)
    expected=c.snapshot(a.tree)
    commit=c.git('rev-parse','--verify',a.revision+'^{commit}').decode().strip()
    archive=c.git('archive','--format=zip',commit)
    with ZipFile(io.BytesIO(archive)) as z:
        actual={n:sha256(z.read(n)).hexdigest() for n in z.namelist() if not n.endswith('/')}
    for n in sorted(expected.keys()|actual.keys()):
        if expected.get(n)!=actual.get(n):
            print('ADD' if n not in actual else 'REMOVE' if n not in expected else 'UPDATE',n)
    c.check(expected==actual,'HOLD: distribution commit differs')
    if a.receipt:
        c.check(plan['phase'] in ('candidate','release'),'receipt requires a candidate')
        print('Reviewed Git trees:', history(c.ROOT,commit))
        c.check(a.tree.resolve() not in a.receipt.resolve().parents,'keep receipt outside')
        with a.receipt.open('x',encoding='utf-8') as f:
            data=receipt(a.tree,commit,actual)
            data['local_archive_sha256']=sha256(archive).hexdigest()
            json.dump(data,f,indent=2)
    print('MATCH',commit,'HOLD')

if __name__=='__main__':
    main()

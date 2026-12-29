# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Offline consumer run and combined report. No upload or approval."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile, ZIP_DEFLATED

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'cmake/distribution'))
import candidate as c
from selftest import diagnostic_workspace


def trial_timeout(value):
    seconds = int(value)
    if not 1 <= seconds <= 14400:
        raise argparse.ArgumentTypeError('expected 1 to 14400 seconds')
    return seconds


def execute(report, name, command, cwd, logfile, inventory, timeout=1800):
    try:
        env = dict(os.environ, PYTHONPATH='', PYTHONDONTWRITEBYTECODE='1')
        for var in ('libis_DIR','libis_ROOT','CMAKE_PREFIX_PATH','CPATH','LIBRARY_PATH','MATLABPATH'):
            env.pop(var, None)
        result = subprocess.run(command, cwd=cwd, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=timeout)
        origin=logfile.name.split('-',1)[0]
        logfile.write_bytes(('TRANSPORT '+origin+'\nINVENTORY '+inventory+'\n').encode()+result.stdout)
        status = 'passed' if result.returncode == 0 else 'failed'
        if b'START_FAILED' in result.stdout:
            status = 'start_failed'
        report[name] = dict(status=status, exit=result.returncode, log=logfile.name,
                            sha256=c.digest(logfile))
    except (OSError, subprocess.TimeoutExpired) as e:
        report[name] = dict(status='start_failed' if isinstance(e,OSError) else 'timeout', error=str(e))


def inspect_received(kit,area):
    from master import verify_delivery
    plan=json.loads((kit/c.META).read_bytes())
    verify_delivery(kit,plan)
    subprocess.run([sys.executable,'-B',kit/'test/docs/license_guides.py'],cwd=kit,check=True)
    # Create a disposable local origin from the exact extracted files.
    def git(where,*args):
        subprocess.run(['git','-c','core.autocrlf=false','-c','commit.gpgsign=false',
                        '-c','user.name=Acceptance','-c','user.email=offline@localhost',
                        *args],cwd=where,check=True,stdout=subprocess.PIPE)
    import shutil
    origin=area/'temporary origin'
    clone=area/'利用者 clone'
    shutil.copytree(kit,origin)
    git(origin,'init','-q')
    git(origin,'add','-f','.')
    git(origin,'commit','-qm','Local inventory rehearsal')
    git(area,'clone','-q','--no-local',str(origin),str(clone))
    c.check(c.snapshot(kit)==c.snapshot(clone),'clone differs')
    subprocess.run([sys.executable,'-B',clone/'cmake/distribution/master.py','check','--files'],cwd=clone,check=True)
    return dict(inventory='passed',documents='passed',zip='passed',local_clone='passed',
                omissions='checked' if plan['phase'] in ('candidate','release') else 'development',remote='not_run')


def local_build(text, ext, proof):
    """Require independent startup and build sessions using the same local gateway."""
    import re
    from datetime import datetime, timezone
    sessions = text.split('LIBIS_MATLAB_STARTED')
    c.check(len(sessions) == 3, 'expected two MATLAB sessions')
    records = []
    for session in sessions[1:]:
        rows = session.splitlines()
        c.check('libis doctor OK' in rows and all(rows.count(item) == 1 for item in ('GATEWAY PASS', 'PROJECT_OK')),
                'incomplete MATLAB source trial')
        record, = [json.loads(line[12:]) for line in rows if line.startswith('LOCAL_BUILD ')]
        records.append(record)
    info = records[0]
    keys = {'scope','release','version','extension','api','architecture','compiler',
            'createdUTC','gateway','classHash','GMP','MPFR'}
    c.check(info == records[1] and set(info) == keys and all(isinstance(x,str) for x in info.values()),
            'inconsistent MATLAB build record')
    architectures = {'mexmaca64':'maca64','mexmaci64':'maci64','mexw64':'win64','mexa64':'glnxa64'}
    update = re.search(r'Update [0-9]+',info['version'])
    c.check(info['scope']=='local-only' and info['api']=='R2018a' and info['extension']==ext and
            info['architecture']==architectures[ext] and info['release']==proof['release'] and
            '('+proof['release']+')' in info['version'] and
            (update.group() if update else 'Initial')==proof['update'] and
            re.fullmatch(r'[A-Za-z0-9_]+ [0-9.]+',info['compiler']) and
            all(re.fullmatch('[a-f0-9]{64}',info[k]) for k in ('gateway','classHash')) and
            all(re.fullmatch(r'[0-9]+[.][0-9]+[.][0-9]+',info[k]) for k in ('GMP','MPFR')),
            'wrong MATLAB build identity')
    created = datetime.strptime(info['createdUTC'],'%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=timezone.utc)
    c.check(datetime.fromisoformat(proof['checked_at'].replace('Z','+00:00')) <= created <= datetime.now(timezone.utc),
            'invalid MATLAB build time')
    return info


def validate_result(key,result,folder):
    status=result['status']
    c.check(status in ('passed','failed','timeout','start_failed','not_run'),'invalid status')
    if status!='passed':
        return
    c.check(result.get('exit')==0 and 'log' in result,'missing trial evidence')
    log=folder/result['log']
    c.check(log.parent==folder and c.digest(log)==result['sha256'],'invalid trial log')
    text=log.read_text(errors='replace')
    if key.startswith('MATLAB:source:'):
        line,=[v for v in text.splitlines() if v.startswith('STABLE ')]
        confirmation=json.loads(line[7:])
        c.confirmation(confirmation['release'],confirmation)
        result['confirmation']=confirmation
        result['local_build']=local_build(text,key.split(':')[-1],confirmation)
    if key.startswith(('MEX:','MASTER:')):
        c.check('PROVIDERS_OK' in text.splitlines(),'missing provider check')
    if key.startswith('C:'):
        target=key.split(':')[1]
        details=result.get('details',{})
        if key.startswith('C:source:'):
            c.check(details.get('detected')==key.split(':')[2],'wrong source platform')
        else:
            c.check(target!='source' and details.get('detected')==target,'wrong binary platform')
        required={'III'} if target=='source' else {'I','II','III'}
        routes=details.get('routes',{})
        c.check(details.get('target')==target and set(routes)==required and
                all(r['status']=='passed' for r in routes.values()) and
                all(routes[k].get('direct')=='passed' for k in required-{'III'}) and
                any(line.startswith('ROUTES ') and json.loads(line[7:])==details
                    for line in text.splitlines()),'route evidence incomplete')
    elif key.startswith('README:'):
        platform=key.split(':')[-1]
        c.check('README PLATFORM '+platform in text.splitlines(),'wrong README platform')
        if not key.startswith('README:source'):
            result['update_kind']='upgrade' if 'UPDATE FROM ' in text else 'reinstall'
            c.check('ROLLBACK PASS '+key[7:] in text,'missing rollback trial')
        c.check('difference = 1' in text and 'README PASS '+key.split(':')[1] in text,'README evidence incomplete')
    elif key.startswith('MEX:'):
        c.check('PASS candidate ' in text and key.split(':')[-1] in text,'ZIP evidence incomplete')
    else:
        c.check(text.splitlines().count('PROJECT_OK')>=2 and 'MATLAB PASS '+key in text,
                'MATLAB restart evidence incomplete')


def run_received(args,report,kit,trial,tests,plan,origin):
    logs=args.out
    def trial_run(*params):
        execute(*params,inventory=report['inventory'],timeout=args.trial_timeout)
    if args.target:
        target = args.target
        c.check(target == 'source' or target in plan['c'], 'target not supplied')
        name = 'C:'+target
        trial_run(tests,name,[sys.executable,'-B',kit/'cmake/distribution/routes.py',target,
                trial/'consumer',*['--cmake-arg='+v for v in args.cmake_arg]],kit,logs/(origin+'-C.log'))
        if tests[name]['status'] == 'passed':
            info = json.loads((trial/'consumer/routes.json').read_bytes())
            required = {'III'} if target == 'source' else {'I','II','III'}
            c.check(set(info['routes']) == required and
                    all(r['status']=='passed' for r in info['routes'].values()),'incomplete C trial')
            c.check(all(info['routes'][r].get('direct')=='passed' for r in required-{'III'}),'direct test missing')
            tests[name]['details'] = info
            if target=='source':
                target_key='source:'+info['detected']
                tests['C:'+target_key]=tests.pop(name)
            else:
                target_key=target
            trial_run(tests,'README:'+target_key,[sys.executable,'-B',kit/'test/package/readme_run.py',
                    '--target',target,'--prefix',trial/'consumer/installed',
                    *(['--previous-prefix',args.previous_prefix.resolve()] if args.previous_prefix else []),
                    *['--cmake-arg='+v for v in args.cmake_arg]],kit,logs/(origin+'-README.log'))
    if args.mex:
        c.check(args.mex in plan['mex'], 'MEX not supplied')
        archive = kit/'matlab/dist'/f"libis-matlab-{plan['stable']}-{args.mex}.zip"
        trial_run(tests,'MEX:'+args.mex,[sys.executable,'-B',kit/'test/package/matlab_user.py',
                archive,'--stable',plan['stable'],'--matlab',args.matlab],trial,logs/(origin+'-MEX.log'))
        trial_run(tests,'MASTER:'+args.mex,[sys.executable,'-B',kit/'test/package/matlab_project.py',
                '--extension',args.mex,'--matlab',args.matlab],trial,logs/(origin+'-MASTER.log'))
    if args.build_confirmed:
        c.check(args.extension in c.PLATFORMS,'specify --extension')
        c.check(not plan['stable'] or args.build_confirmed==plan['stable'],'different stable release')
        c.check(args.confirmation,'provide --confirmation JSON from the latest stable check')
        proof=json.loads(args.confirmation.read_bytes())
        c.confirmation(args.build_confirmed,proof)
        report['confirmation']=proof
        src=trial/'日本語 clean source'
        # Reuse only the received bytes, never repair missing inputs from Git.
        import shutil
        shutil.copytree(kit,src)
        for folder in (src/'matlab/bin').glob('R*'):
            if folder.is_dir():
                shutil.rmtree(folder)
        for folder in (src/'matlab/dist',src/'lib'):
            if folder.is_dir():
                shutil.rmtree(folder)
        c.matlab_inputs(src,developer=False)
        c.check(not list(src.rglob('multi_mex.mex*')), 'unexpected prebuilt MEX')
        report.setdefault('source_origins',[]).append(origin)
        trial_run(tests,'MATLAB:source:'+args.extension,[sys.executable,'-B',src/'test/package/matlab_project.py',
                '--extension',args.extension,'--build-confirmed',args.build_confirmed,'--confirmation',args.confirmation.resolve(),
                '--matlab',args.matlab,*['--cmake-arg='+v for v in args.cmake_arg]],trial,logs/(origin+'-source.log'))


def outcome(tests, keys):
    states = {tests[key]['status'] for key in keys}
    if not states:
        return 'not_applicable'
    if states - {'passed', 'not_run'}:
        return 'failed'
    return 'incomplete' if 'not_run' in states else 'passed'


def supplied_keys(tests):
    supplied = set()
    for key in tests:
        kind, _, target = key.split('|', 1)[1].partition(':')
        if kind in ('MEX', 'MASTER') or (
                kind in ('C', 'README') and target and target.split(':', 1)[0] != 'source'):
            supplied.add(key)
    return supplied


def release_summary(tests, policy, inventory):
    groups = ('required', 'post_publication', 'blocked')
    c.check(isinstance(policy, dict) and set(policy) == {'inventory', *groups}
            and policy['inventory'] == inventory, 'wrong scope or inventory')
    # A failed route III probe has no platform yet. Keep its failure in
    # the aggregate while checking the planned platform keys separately.
    planned = {k for k, v in tests.items()
               if not (k in ('zip|C:source', 'clone|C:source')
                       and v['status'] not in ('passed', 'not_run'))}
    keys = []
    for group in groups:
        rows = policy[group]
        c.check(isinstance(rows, list) and all(isinstance(k, str) for k in rows),
                'invalid scope group')
        keys.extend(rows)
    required = policy['required']
    c.check(required and len(keys) == len(planned) and set(keys) == planned
            and supplied_keys(tests).issubset(required), 'invalid scope partition')
    passed = sum(tests[k]['status'] == 'passed' for k in required)
    pending = sum(tests[k]['status'] == 'not_run' for k in required)
    return dict(release_scope=policy, release_scope_tests=outcome(tests, required),
                release_scope_required=len(required), release_scope_passed=passed,
                release_scope_failed=len(required)-passed-pending,
                release_scope_unexecuted=pending)


def classify(tests, deferred, policy=None):
    """Supplement existing machine statuses without giving credit for skipped work."""
    result = {}
    for key, trial in tests.items():
        status = trial['status']
        result[key] = dict(state={'passed':'PASS','not_run':'NOT_RUN'}.get(status,'FAIL'))
    c.check(isinstance(deferred, dict), 'invalid deferrals')
    for key, item in deferred.items():
        c.check(key in tests and tests[key]['status']=='not_run', 'cannot defer this trial')
        c.check(isinstance(item, dict) and set(item)=={'state','reason'} and
                item['state'] in ('BLOCKED','NOT_APPLICABLE','EXCLUDED','POST_PUBLICATION') and
                isinstance(item['reason'], str) and item['reason'].strip(), 'invalid deferral')
        if policy is not None:
            state = item['state']
            c.check((key in policy['post_publication'] and state == 'POST_PUBLICATION')
                    or (key in policy['blocked'] and state == 'BLOCKED'),
                    'deferral outside approved scope: ' + key)
        result[key] = item
    return result


def run(args, report):
    plan = c.selection(json.loads(args.plan.read_bytes()))
    report['selection'] = plan
    root = args.tree.resolve()
    c.check(root not in args.out.resolve().parents, 'keep reports outside candidate')
    report['files'] = c.audit(root, plan, args.work)
    report['inventory'] = sha256(json.dumps(c.snapshot(root),sort_keys=True).encode()).hexdigest()
    report['builds'] = json.loads((root/'lib/TESTS.json').read_bytes())['targets'] if plan['c'] else {}
    tests = report['checks']
    known=c.git('show',plan['source']+':cmake/distribution/targets.txt').decode().splitlines()
    targets=[k if k in plan['c'] else 'source:'+k for k in known]
    expected=[kind+key for key in targets for kind in ('C:','README:')]
    expected+=['MEX:'+k for k in plan['mex']]
    expected+=['MASTER:'+k for k in plan['mex']]
    def both(keys):
        return [origin+'|'+key for origin in ('zip','clone') for key in keys]
    expected+=['MATLAB:source:'+ext for ext in sorted(c.PLATFORMS)]
    expected=both(expected)
    report['omissions']=plan['omissions']
    report['rights']='separate review' if plan['phase']=='release' else 'D1 HOLD'
    report['approval']='not granted'
    report['not_applicable']= ([] if plan['c'] else ['I','II'])+([] if plan['mex'] else ['MEX ZIP','MEX master'])
    with diagnostic_workspace() as tmp:
        area = Path(tmp).resolve()
        kit = area/'利用者 kit'
        with ZipFile(area/'input.zip','w',compression=ZIP_DEFLATED) as archive:
            for name in c.snapshot(root):
                archive.write(root/name,name)
        with ZipFile(area/'input.zip') as archive:
            archive.extractall(kit)
        c.check(c.snapshot(kit) == c.snapshot(root), 'ZIP contents differ')
        report['delivery']=inspect_received(kit,area)
        report['zip_roundtrip'] = 'passed'
        for origin,received in [('zip',kit),('clone',area/'利用者 clone')]:
            trial=area/origin
            trial.mkdir()
            local={}
            run_received(args,report,received,trial,local,plan,origin)
            for key,result in local.items():
                if key.startswith('C:source:') and key.split(':')[2] not in known:
                    raise ValueError('unsupported source platform: '+key)
                tests[origin+'|'+key]=result
    for path in args.merge:
        data = json.loads(path.read_bytes())
        c.check(data.get('inventory') == report['inventory'] and data['selection']==plan and
                data.get('zip_roundtrip')=='passed' and data.get('delivery')==report['delivery'] and not data.get('error'), 'other candidate')
        for key, result in data['checks'].items():
            if result['status'] == 'not_run':
                continue
            c.check(key not in tests, 'duplicate result '+key)
            c.check(key in expected or key in both(['C:source']+[k+'source:'+v for v in known for k in ('C:','README:')]), 'unknown check')
            if result['status'] == 'passed':
                c.check(result.get('exit') == 0 and 'log' in result, 'missing evidence')
            if 'log' in result:
                c.check(Path(result['log']).name == result['log'], 'invalid log')
                c.check(c.digest(path.parent/result['log']) == result['sha256'], 'log mismatch')
                dest = args.out/('merged-'+str(len(tests))+'.log')
                dest.write_bytes((path.parent/result['log']).read_bytes())
                result['log'] = dest.name
            tests[key] = result
    for key in expected:
        tests.setdefault(key,dict(status='not_run'))
    for key,result in tests.items():
        origin,label=key.split('|',1)
        inventory=report['inventory']
        if result['status']=='passed':
            c.check((args.out/result['log']).read_bytes().startswith(('TRANSPORT '+origin+'\nINVENTORY '+inventory+'\n').encode()),
                    'wrong transport or inventory evidence')
        validate_result(label,result,args.out)
        if label.startswith('MATLAB:source:') and result['status']=='passed' and plan['stable']:
            c.check(result['confirmation']['release']==plan['stable'],'different verified stable release')
    report['matlab_source']={k:v['status'] for k,v in tests.items() if '|MATLAB:source:' in k}
    report['updates']={k:dict(status=v['status'],kind=v.get('update_kind')) for k,v in tests.items() if '|README:' in k and '|README:source' not in k}
    report['C_complete']=all(tests[k]['status']=='passed' for k in tests if k.split('|')[1].startswith(('C:','README:')))
    report['supplied_tests'] = outcome(tests, supplied_keys(tests))
    report['unexecuted']=[k for k,v in tests.items() if v['status']=='not_run']
    report['failed']=[k for k,v in tests.items() if v['status'] not in ('passed','not_run')]
    scope = getattr(args, 'release_scope', None)
    policy = json.loads(scope.read_bytes()) if scope else None
    if scope:
        report.update(release_summary(tests, policy, report['inventory']))
    path = getattr(args, 'deferred', None)
    report['classification'] = classify(tests, json.loads(path.read_bytes()) if path else {}, policy)
    report['post_publication'] = sorted(k for k,v in report['classification'].items()
                                        if v['state']=='POST_PUBLICATION')
    states = {t['status'] for t in tests.values()}
    report['technical'] = ('passed' if states == {'passed'} else
                           'incomplete' if states <= {'not_run','passed'} else 'failed')


def exit_status(report, selected=()):
    """Permit a successful partial job without changing the aggregate status."""
    if report.get('error') or report.get('failed') or report['technical']=='failed':
        return 1
    if selected:
        return 0 if all(report['checks'].get(origin+'|'+key,{}).get('status')=='passed'
                        for key in selected for origin in ('zip','clone')) else 1
    return 0 if report['technical']=='passed' else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tree',type=Path)
    parser.add_argument('--plan',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--target')
    parser.add_argument('--trial-timeout',type=trial_timeout,default=1800,help='seconds per trial (default 1800)')
    parser.add_argument('--previous-prefix',type=Path)
    parser.add_argument('--cmake-arg',action='append',default=[])
    parser.add_argument('--mex')
    parser.add_argument('--extension')
    parser.add_argument('--confirmation',type=Path)
    parser.add_argument('--build-confirmed',help='opt in after latest stable MATLAB confirmation')
    parser.add_argument('--matlab', default='matlab')
    parser.add_argument('--release-scope', type=Path, help='private inventory-bound trial partition')
    parser.add_argument('--deferred',type=Path,help='local reasons for unexecuted checks after merging')
    parser.add_argument('--merge',action='append',type=Path,default=[])
    parser.add_argument('--selected-only',action='store_true',
                        help='exit 0 for a passed named target or source MEX trial, retain aggregate status')
    args = parser.parse_args()
    selected = []
    if args.selected_only:
        if args.merge or args.mex or args.target=='source':
            parser.error('--selected-only needs a named target or a source MEX trial')
        if args.target:
            selected.extend(['C:'+args.target,'README:'+args.target])
        if args.build_confirmed and args.extension:
            selected.append('MATLAB:source:'+args.extension)
        if not selected:
            parser.error('no selected trial')
    args.out.mkdir(parents=True,exist_ok=False)
    report = dict(publication='HOLD',technical='failed',checks={},trial_timeout=args.trial_timeout,
                  scope='local contents and runtime only; does not authorize distribution')
    try:
        run(args,report)
    except Exception as error:
        report['error'] = str(error)
    finally:
        c.write(args.out/'report.json',report)
    print(report['technical'],report.get('error',''),args.out/'report.json','HOLD')
    return exit_status(report, selected)


if __name__ == '__main__':
    sys.exit(main())

# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Combine build and route evidence for a complete local candidate."""
import argparse
import json
from pathlib import Path
import re
from master import ROOT, check, digest, verified


def summarize(reports, executions):
    check((ROOT/'lib/MASTER.json').is_file(),
          'No static inventory. Use test/package/acceptance.py for source-only candidates.')
    archives = verified(ROOT)
    builds = json.loads((ROOT/'lib/TESTS.json').read_bytes())['targets']
    manifest = digest(ROOT/'lib/MASTER.json')
    rows = {}
    for report in reports:
        data = json.loads(report.read_bytes())
        name = data['target']
        check(name in archives and name not in rows and name == data['detected'], name)
        check(data['inventory'] == manifest and data['compiler'], 'stale report: '+name)
        routes = data['routes']
        check(set(routes) == {'I', 'II', 'III'}, name)
        for route, row in routes.items():
            if route in ('I', 'II'):
                check(row['archive_sha256'] == digest(archives[name]), name)
            check(re.fullmatch('[0-9a-f]{64}', row['archive_sha256']), name)
            if row['status'] == 'linked':
                check(name.startswith('linux/') and executions, 'missing execution: '+name)
                cpu = name.split('/')[1]
                log = executions/(cpu+'.log')
                lines = log.read_text(errors='replace').splitlines()
                check(any(line.endswith('CPU '+cpu) for line in lines) and
                      'DIAG '+route+' '+row['diag_sha256'] in lines and
                      'PASS '+route+' '+row['exe_sha256']+' difference = 1' in lines, name)
                row.update(status='passed', execution_log_sha256=digest(log))
            check(row['status'] == 'passed', name)
        rows[name] = dict(build=builds[name], consumer=data)
    check(set(rows) == set(archives), 'missing targets: '+str(sorted(set(archives)-set(rows))))
    return dict(inventory=manifest, targets=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reports', nargs='+', type=Path)
    parser.add_argument('--executions', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = summarize(args.reports, args.executions)
    with args.output.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, indent=2)
    print('All targets passed I, II and III:', len(result['targets']))

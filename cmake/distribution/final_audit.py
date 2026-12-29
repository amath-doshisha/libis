# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Create or independently recheck a local distribution rehearsal. No publication."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import candidate as c
import handoff as h
from license_bundle import source_documents


def exact(tree, expected, checkout=False):
    paths = {}
    for p in tree.rglob('*'):
        name = p.relative_to(tree)
        if checkout and name.parts[0] == '.git':
            continue
        c.check(not p.is_symlink(), str(name))
        if not p.is_dir():
            paths[name.as_posix()] = c.digest(p)
    c.check(paths == expected, 'unexpected or changed distribution files')


def git(root, *args):
    return h.git(root, '-c', 'protocol.allow=never', '-c', 'protocol.file.allow=always',
                 '-c', 'commit.gpgsign=false', '-c', 'user.name=Local audit',
                 '-c', 'user.email=offline@localhost', *args)


def build(tree, out, index):
    repo = out/'repository'
    repo.mkdir()
    for name in index:
        (repo/name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(tree/name, repo/name)
    git(repo, 'init', '-q', '-b', 'master')
    git(repo, 'add', '-f', '.')
    release = json.loads((tree/c.META).read_bytes())['phase'] == 'release'
    git(repo, 'commit', '-qm', 'Release libis' if release else 'Local candidate only')
    git(repo, 'archive', '--format=zip', '--prefix=libis-master/',
        '-o', str(out/'libis-master.zip'), 'HEAD')
    git(out, 'clone', '-q', '--no-local', str(repo), 'clone')
    git(out/'clone', 'remote', 'remove', 'origin')


def inspect(tree, out, index):
    repo = out/'repository'
    revision = h.master_commit(repo)
    c.check(git(repo, 'rev-list', '--all') == revision and not git(repo, 'remote'),
            'expected one isolated commit')
    if json.loads((tree/c.META).read_bytes())['phase'] == 'release':
        c.check(git(repo,'log','-1','--format=%B') == 'Release libis' and
                'localhost' not in git(repo,'log','-1','--format=%ae %ce'),
                'configure release author and committer before building')
    c.check(h.history(repo, revision) == 1, 'unexpected history')
    exact(repo, index, True)
    clone = out/'clone'
    c.check(h.master_commit(clone) == revision and git(clone, 'rev-list', '--all') == revision,
            'unexpected clone revision')
    exact(clone, index, True)
    archive = out/'libis-master.zip'
    with tempfile.TemporaryDirectory() as temp:
        exact(h.extract(archive, temp), index)
    record = h.receipt(tree, revision, index)
    record['local_archive_sha256'] = c.digest(archive)
    return record


def run(tree, work, out, verify):
    plan = c.selection(json.loads((tree/c.META).read_bytes()))
    c.check(plan['phase'] in ('candidate','release'), 'candidate only')
    c.check(not out.is_relative_to(tree) and not out.is_relative_to(c.ROOT.resolve()),
            'keep rehearsal outside source and candidate')
    c.audit(tree, plan, work)
    index = c.snapshot(tree)
    exact(tree, index)
    source_documents(lambda name: (tree/name).read_bytes())
    h.matlab_source_only(index, tree)
    if not verify:
        with c.staged(out) as stage:
            build(tree, stage, index)
            c.write(stage/'receipt.json', inspect(tree, stage, index))
    record = inspect(tree, out, index)
    c.check(json.loads((out/'receipt.json').read_bytes()) == record, 'receipt mismatch')
    print('Verified local ZIP and clone', record['commit'], len(index), 'files; publication HOLD')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('tree','work','out'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--verify', action='store_true')
    a = parser.parse_args()
    run(a.tree.resolve(), a.work.resolve(), a.out.resolve(), a.verify)

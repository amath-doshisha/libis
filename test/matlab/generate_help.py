# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Regenerate standalone MATLAB help from setup/commands.json."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'setup'))
from setup import ROOT, help_lines


def render(source):
    before, rest = source.split('% BEGIN GENERATED HELP\n')
    _, after = rest.split('% END GENERATED HELP')
    lines = ["if any(strcmp(args,'ja'))"]
    for ja in (True, False):
        if not ja:
            lines.append('else')
        short = list(help_lines(ja, False, True))
        full = list(help_lines(ja, True, True))
        index = next(i for i, pair in enumerate(zip(short, full)) if pair[0] != pair[1])
        assert full[-len(short[index:]):] == short[index:]
        for block, indent in [(short[:index], '    '), (full[index:index-len(short)], '        '),
                              (short[index:], '    ')]:
            if len(indent) == 8:
                lines.append('    if detail')
            lines.append(indent + 'fprintf([ ...')
            for line in block:
                text = line.replace("'", "''").replace('%', '%%')
                lines.append(indent + "    '" + text + r"\n' ...")
            lines[-1] = lines[-1][:-4] + ']);'
            if len(indent) == 8:
                lines.append('    end')
    return before + '% BEGIN GENERATED HELP\n' + '\n'.join(lines) + '\nend\n% END GENERATED HELP' + after


if __name__ == '__main__':
    path = ROOT/'libis.m'
    path.write_text(render(path.read_text(encoding='utf-8')), encoding='utf-8')

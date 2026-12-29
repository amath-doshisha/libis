# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Keep private builds linked to the shared libraries selected by CMake."""
from pathlib import Path
import re
import sys


def stage(build, platform):
    if platform not in ('darwin','linux'):
        raise ValueError('Expected macOS or Linux')
    cache=(build/'CMakeCache.txt').read_text(encoding='utf-8')
    folder=build/'tested/libis-deps'
    folder.mkdir()
    for key,major in [('GMP','10'),('MPFR','6')]:
        value,=re.findall('^'+key+'_LIBRARY:[^=]+=(.+)$',cache,re.M)
        provider=Path(value).resolve(strict=True)
        if not provider.is_file():
            raise ValueError(value)
        suffix='.'+major+'.dylib' if platform=='darwin' else '.so.'+major
        (folder/('lib'+key.lower()+suffix)).symlink_to(provider)


if __name__=='__main__':
    stage(Path(sys.argv[1]),sys.platform)

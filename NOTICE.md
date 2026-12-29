# libis notices for use and redistribution

[日本語版](NOTICE.ja.md)

Copyright (c) 2015-2026 Koichi Kondo

The original code, examples, tests and documentation in this revision use the [MIT License](LICENSE). Retain the grant. [Third-party components](THIRD-PARTY.md) have separate terms. This grant does not apply retroactively to older binaries. External distribution of evaluation artifacts is on hold.

## MATLAB / MEX

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project.

The MathWorks, Inc. or its licensors retain copyright in their materials. MathWorks software and supplied code remain subject to the applicable MathWorks agreement. The MIT grant does not automatically extend to the entire compiled MEX file.

## Using and redistributing GMP and MPFR

**libis uses GMP and GNU MPFR under GNU LGPL version 3.** The original libis work uses the MIT License. Normally users install compatible, replaceable shared libraries separately.

Keep GPL-3.0.txt, LGPL-3.0.txt and README.md with these notices. Find them in cmake/licenses/ in source, share/doc/libis/licenses/ in CMake installations and C ZIPs, and licenses/ in copies and MATLAB ZIPs.

Review LGPL §3 for object code incorporating header material and §4 for combined works. Identify the libraries and terms on each copy and include both GPL and LGPL texts. If displaying runtime copyright notices, include those of both libraries and direct users to the licenses.

Permit changes to the library portions and reverse engineering to debug those changes. For §4(d)(1), test replacement with compatible modified versions on the user's system.

## Redistributing MT19937

Retain the opening notices in mt19937ar.c and mt19937ar.h. Include the full text below with static and shared libraries, programs and MEX files. Obtain prior written permission before using the authors' names for endorsement.

THIRD-PARTY.txt also carries this text under share/doc/libis/ in C installations and ZIPs, or at the MATLAB ZIP root. Supply notices even for individual binaries.

```text
Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
All rights reserved.
Copyright (C) 2005, Mutsuo Saito,
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

  1. Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.

  2. Redistributions in binary form must reproduce the above copyright
     notice, this list of conditions and the following disclaimer in the
     documentation and/or other materials provided with the distribution.

  3. The names of its contributors may not be used to endorse or promote
     products derived from this software without specific prior written
     permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## GeneralHashFunctions provenance

- Downloaded the [C ZIP](https://www.partow.net/downloads/GeneralHashFunctions_-_C.zip) from the [author](https://www.partow.net/programming/hashfunctions/index.html) on 2026-12-28. SHA-256 `2879f02a169e9494a4111bc6e2f00412d5dd3b919f8f6ac2b2eb5b3180e12c07`.
- Verified MIT markings in GeneralHashFunctions.c, GeneralHashFunctions.h and HashTest.c and included the grant in each file. Retained the one-argument API, function pointer types and bilingual descriptions. strlen measures up to the first NUL. Test output and exit codes follow libis conventions.
- This applies to the imported source. Older archives, MEX files and ZIPs retain their original terms.

## Distribution checklist

1. Include LICENSE, NOTICE.md, THIRD-PARTY.md and original license texts. CMake extracts MT19937 and GeneralHashFunctions notices and adds GNU dependency information to THIRD-PARTY.txt.
2. Record commit, OS, CPU, dependency versions, linkage and bundled files. Follow matlab/DISTRIBUTION.md for MEX. CMake installs DISTRIBUTION.md beside this notice for MEX.
3. Inspect installed and extracted files in a clean directory. Exclude home paths, personal settings and test output. Never archive a working tree wholesale.

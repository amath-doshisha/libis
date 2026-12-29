# Using and redistributing libis

[日本語版](license.ja.md)

Copyright (c) 2015-2026 Koichi Kondo

Original libis code and documentation are licensed under the MIT License. See [LICENSE](../../LICENSE). External distribution is on hold for evaluation kits and legacy binaries.

## Before using libis

Teaching, research, commercial use, modification and redistribution are permitted. Include the copyright and permission notices in all copies or substantial portions, including samples and tests. Citation is appreciated but optional.
- Third-party licenses apply to their respective components. Review the [notices](../../NOTICE.md) and [component inventory](../../THIRD-PARTY.md) for provenance and scope. A successful build or test grants no distribution rights.
- Before relying on numerical results, check precision, convergence and residuals. Record the revision and environment so others can reproduce your work.

## What to check for each artifact

|Artifact|Checks|
|---|---|
|C sources and headers|Keep the copyright notices, three conditions and disclaimer for [MT19937](../../cmake/licenses/MT19937.txt). Obtain prior written permission before using contributors’ names for endorsement. Keep the copyright and permission notices for the current MIT version of [GeneralHashFunctions](../../cmake/licenses/GeneralHashFunctions.txt).|
|Static libraries, shared libraries and executables|libis uses GMP and MPFR under GNU LGPL v3. Inspect the final binary’s dependencies and review the [replacement and relinking instructions](../../cmake/licenses/README.md), [LGPL v3](../../cmake/licenses/LGPL-3.0.txt) and [GPL v3](../../cmake/licenses/GPL-3.0.txt).|
|MATLAB and MEX|The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally. Use a separately licensed, compatible MATLAB installation. The SDK and runtime are excluded. Follow the [review procedure](../../matlab/DISTRIBUTION.md) to check the agreement, intended use and source provenance. A written reply is unnecessary if there are no unresolved questions or specific approval requirements. Withhold unresolved material.|

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project.

Do not distribute an evaluation kit when redistribution in BUILD.json is set to hold.

## Distributing programs that use GMP and MPFR

Users install GMP and MPFR separately. Static libis can use shared dependencies. New MEX builds must link directly to both shared libraries.

1. Identify both libraries and their use under GNU LGPL v3 with every copy. Include the GPL and LGPL texts. Check §3 for code from headers.
2. For combined works, allow changes to the library portions and reverse engineering to debug those changes. If the program displays copyright notices, include the libraries’ notices and directions to both texts.
3. Under §4(d)(1), test the program with compatible modified versions of the shared libraries on the user’s system. For static linking under §4(d)(0), supply Minimal Corresponding Source and relinkable Corresponding Application Code under GPL §6 procedures, together with any required Installation Information.

## Match notices to the build

1. Compare the source commit with BUILD.json and THIRD-PARTY.txt in the ZIP. The switch to MIT-licensed GeneralHashFunctions occurred at 2688a5e8. The current grant does not replace the Common Public License notice in the older f1191057 C build or MEX files made with it.
2. Current CMake installs and C kits put LICENSE, NOTICE.md, THIRD-PARTY.md and licenses/ under share/doc/libis/. Copied installations and MATLAB kits put them at the top level. If files are missing or inconsistent, keep revisions separate and stop redistribution.
3. Inspect the executable produced by linking your own program against a static archive. Check whether users can substitute compatible shared libraries or whether you can supply source, objects and instructions for relinking with modified libraries. Notices alone do not settle this question.

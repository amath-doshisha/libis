# MATLAB and MEX use and redistribution

[日本語版](DISTRIBUTION.ja.md)

**External MEX distribution is on hold.** Earlier builds keep their original terms. Exclude MATLAB, MATLAB Runtime, the SDK and MathWorks headers, sources and libraries. Users need a licensed release for their OS and CPU.

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project.

Check the applicable terms for all MathWorks code, including version information linked into a MEX. Do not assume the entire binary is MIT licensed.

## MATLAB distribution scope

Only original sources are candidates. Decide C availability separately. Use a licensed MATLAB development environment and build MEX locally following `matlab/README.md` in the source tree.

|Material|Handling|
|---|---|
|Original .m files, multi_mex.c, matlab/c/, build instructions, tests and examples|Apply MIT only to original work with verified provenance and terms.|
|MathWorks headers, libraries, version source and objects|Use the user's installation. Exclude these files from delivery.|
|Generated, older or experimental MEX and dedicated ZIPs|Local development and evaluation only, regardless of test or license review results.|

Retain matlab_add_mex and the standard c_mexapi_version.c. The MIT grant does not extend to supplied code.

## When to contact MathWorks

Record contract revision, relevant files, reasoning and date privately. Follow any specific prior approval requirements.

|Situation|Action|
|---|---|
|Original sources only, no uncertainty|Once contract coverage, purpose, origin and scope are established, this project requires neither a formal inquiry nor a written reply.|
|Unverified or unclear|Withhold affected files. Trace their origin, consult the contract administrator and contact MathWorks formally if issues remain.|
|Reconsidering external MEX distribution|Outside current scope. Review supplied code and redistribution terms and contact MathWorks as needed before changing policy.|

A decision that no inquiry is needed does not authorize publication.

### Provenance and scope

Distinguish calls to public APIs from copied or adapted implementations and samples. Assess each C source independently of the built MEX. Exclude third-party and uncertain code from the project's MIT grant.

Review the origin and terms of each source file separately from the resulting MEX binary. Calling a documented API differs from copying or adapting supplied code. Do not claim third-party or unverified material as original MIT-licensed libis code.

## Rights holder checklist

1. Review license_agreement.txt, License Offering and supplements for the actual release. Record author, affiliation, intended use and recipients. Pay particular attention to institutional licenses and commercial use.
2. Review R2026b Program Offering Guide Part 2 §1 (User Files) for supplied source, duplication or substitution of product functionality and contractual restrictions on original MATLAB code and MEX.
3. For any future MEX distribution review version code such as c_mexapi_version.c, §2 (Derivative Forms), §3.4 (API Code) and the definition of Application, including whether a non-standalone MEX qualifies.
4. Save dates, release, update, OS, CPU, compiler, API, build steps, loaded paths, SHA-256 and target test evidence. Review libis and third-party permissions and GMP/MPFR replacement and relinking separately.
5. Confirm rights to source and require explicit approval after review. Distributing MEX would also require a change of policy.

The [MathWorks Program Offering Guide](https://www.mathworks.com/help/pdf_doc/offering/offering.pdf) is a reference. The applicable agreement and version govern. This procedure grants no MathWorks rights.

These files require a separately licensed, compatible MATLAB installation. Do not redistribute this evaluation kit. Check the applicable agreement and offering, provenance of generated and linked components, and third-party obligations before any release. Passing a build or a file check does not grant redistribution rights.

## GMP and MPFR notices and replacement

Link new MEX files directly and dynamically to separately installed GMP and MPFR. State GNU LGPL v3 coverage and attach both GNU texts and notices. For §4(d)(1) verify compatible modified providers in the target MATLAB and record loaded paths, versions and results.

Keep static legacy builds private pending review of §4(d)(0) relinking materials, MathWorks terms and delivery scope. Successful replacement alone cannot authorize publication.

# libis MATLAB test ZIP

[日本語版](INSTALL.ja.md)

**Local evaluation only.** Compare release and extension in BUILD.json beside this file with `['R' version('-release')]` and `mexext`. MATLAB is separate. Keep the class and gateway together in a fresh directory.

This ZIP contains an evaluation binary. Do not redistribute this kit.

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project.

1. In a new session supply the absolute extraction path. Leave the working folder unchanged and avoid genpath.
2. Expect `libis OK`, 5, a product column [3;7] and midpoint and radius [5 3].

```matlab
root = '/absolute/path/to/kit';
addpath(fullfile(root,'matlab','bin'))
libis_setup
disp(double(multi(2)+multi(3)))
disp(double(multi([1 2;3 4])*multi([1;1])))
v = imulti(2,8);
disp([double(imulti_mid(v)) double(imulti_rad(v))])
```

Run libis_doctor for new gateways and libis_verify before detaching. Save your work and run `clear v; libis_unsetup`. Repeat the first three lines after restarting or detaching. For a different platform obtain the complete source and follow the [build guide](README.md). The kit alone cannot run libis_build_check or rebuild. Review [distribution conditions](DISTRIBUTION.md).

Use this ZIP only for private evaluation. For normal installation build the MEX locally from the complete source tree. A matching extension alone does not establish compatibility.

<!-- gateway begin -->
<details>
<summary>Private evaluation ZIP only</summary>

Verify the supplied SHA-256. Extract to a new release-specific directory and compare release and extension in BUILD.json with the MATLAB release and mexext output from MATLAB. Exclude UNVERIFIED and preview builds from normal use.

### Using a matching test gateway

In a new session set root to the absolute parent of matlab. Keep your working folder.

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
libis_setup
libis_check
```

For the current release and architecture, try R2018a then R2017b. Each API prefers appleclang, msvc, clang, then remaining names alphabetically. Automatic selection runs scalar, matrix and interval tests and skips failed candidates with a warning. Explicit selection never falls back. Resolve mixed versions or classes before retrying. Verification needs the JVM. Old ZIPs may lack libis_check.

Run `libis_verify` to check all runtime files. After detaching add matlab/bin again.

Run `libis_doctor` on new packaged or local builds to verify files, gateway, computations and loaded dependencies.

</details>
<!-- gateway end -->

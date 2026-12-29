# libis for MATLAB · Release

[日本語版](README.ja.md)

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project.

<!-- dependencies begin -->
### Installing and replacing GMP and MPFR

Install ABI-compatible shared libraries separately. Close MATLAB before testing. Keep baseline and modified versions separate.

- macOS searches libis-deps beside the MEX for libgmp.10.dylib and libmpfr.6.dylib. Use trusted compatible files or symlinks.
- Windows needs the matching DLL directory first on PATH before starting MATLAB. Keep MSVC and MSYS2 libraries separate.
- Linux searches LD_LIBRARY_PATH at startup for libgmp.so.10 and libmpfr.so.6. Check libraries already loaded by MATLAB.

Inspect `d = multi_mex('libis_dependencies')`. Restart and test original libraries, GMP only, MPFR only and both replaced. Confirm actual providers, versions, results and unchanged gateway hash.

<!-- dependencies end -->

No MEX supplied. Build locally.

Use the source instructions for a local build. For a private test ZIP, verify the supplied gateway. See `matlab/BUILD.md` in the source tree for maintainer checks.

<!-- instructions begin -->

<!-- environment section -->

Inspect MATLAB first. R2017b and R2018a identify complex APIs independently of the release.

```matlab
disp(['R' version('-release')])
disp(computer('arch'))
disp(mexext)
```

<!-- source section -->

<a id="build-from-source"></a>

### Building from source

Use the complete tree, Python 3.9+, MATLAB with the JVM, and a configured C compiler. MATLAB must find otool, install_name_tool, codesign and nm on macOS or llvm-nm and llvm-readobj on Windows and Linux. The prerequisite check tests write access and CMake configuration. Only the later make command builds the MEX.

<a id="platform-commands"></a>

**From the terminal**

Choose one command from the source root. Each row is independent. Replace R2026b with the latest stable release verified just before building. MSYS2 support is experimental.

**macos-brew**

|Action|Command|
|---|---|
|setup|`./setup/macos-brew.sh setup --release R2026b --gui`|
|build|`./setup/macos-brew.sh build --release R2026b --batch`|
|start|`./setup/macos-brew.sh start --gui`|
|enable|`./setup/macos-brew.sh enable`|
|copy|`./setup/macos-brew.sh copy`|
|install|`./setup/macos-brew.sh install`|
|update|`./setup/macos-brew.sh update --release R2026b --gui`|
|disable|`./setup/macos-brew.sh disable`|
|uninstall|`./setup/macos-brew.sh uninstall`|
|status|`./setup/macos-brew.sh status`|

**macos**

|Action|Command|
|---|---|
|setup|`./setup/macos.sh setup --release R2026b --gui`|
|build|`./setup/macos.sh build --release R2026b --batch`|
|start|`./setup/macos.sh start --gui`|
|enable|`./setup/macos.sh enable`|
|copy|`./setup/macos.sh copy`|
|install|`./setup/macos.sh install`|
|update|`./setup/macos.sh update --release R2026b --gui`|
|disable|`./setup/macos.sh disable`|
|uninstall|`./setup/macos.sh uninstall`|
|status|`./setup/macos.sh status`|

**linux**

|Action|Command|
|---|---|
|setup|`./setup/linux.sh setup --release R2026b --gui`|
|build|`./setup/linux.sh build --release R2026b --batch`|
|start|`./setup/linux.sh start --gui`|
|enable|`./setup/linux.sh enable`|
|copy|`./setup/linux.sh copy`|
|install|`./setup/linux.sh install`|
|update|`./setup/linux.sh update --release R2026b --gui`|
|disable|`./setup/linux.sh disable`|
|uninstall|`./setup/linux.sh uninstall`|
|status|`./setup/linux.sh status`|

**windows-ucrt64**

|Action|Command|
|---|---|
|setup|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|build|`./setup/windows-ucrt64.sh build --release R2026b --batch`|
|start|`./setup/windows-ucrt64.sh start --gui`|
|enable|`./setup/windows-ucrt64.sh enable`|
|copy|`./setup/windows-ucrt64.sh copy`|
|install|`./setup/windows-ucrt64.sh install`|
|update|`./setup/windows-ucrt64.sh update --release R2026b --gui`|
|disable|`./setup/windows-ucrt64.sh disable`|
|uninstall|`./setup/windows-ucrt64.sh uninstall`|
|status|`./setup/windows-ucrt64.sh status`|

**windows-clang64**

|Action|Command|
|---|---|
|setup|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|build|`./setup/windows-clang64.sh build --release R2026b --batch`|
|start|`./setup/windows-clang64.sh start --gui`|
|enable|`./setup/windows-clang64.sh enable`|
|copy|`./setup/windows-clang64.sh copy`|
|install|`./setup/windows-clang64.sh install`|
|update|`./setup/windows-clang64.sh update --release R2026b --gui`|
|disable|`./setup/windows-clang64.sh disable`|
|uninstall|`./setup/windows-clang64.sh uninstall`|
|status|`./setup/windows-clang64.sh status`|

**windows-msvc**

|Action|Command|
|---|---|
|setup|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|
|build|`.\setup\windows-msvc.ps1 build --release R2026b --batch`|
|start|`.\setup\windows-msvc.ps1 start --gui`|
|enable|`.\setup\windows-msvc.ps1 enable`|
|copy|`.\setup\windows-msvc.ps1 copy`|
|install|`.\setup\windows-msvc.ps1 install`|
|update|`.\setup\windows-msvc.ps1 update --release R2026b --gui`|
|disable|`.\setup\windows-msvc.ps1 disable`|
|uninstall|`.\setup\windows-msvc.ps1 uninstall`|
|status|`.\setup\windows-msvc.ps1 status`|

<a id="compatibility"></a>

**Legacy commands and name conflicts**

Run `libis('help')` from the source root to list operations. Replace `libis_start` with `libis('start')`, and replace `libis_install_user` and `libis_setup_user` with `libis('install',...)` and `libis('setup',...)`. For other operations, strip the `libis_` prefix and pass the action first, keeping the remaining arguments in order.

Only for the ten legacy commands, run `addpath(fullfile(pwd,'setup','compat'))` from the source root. Keep the source root as the current folder while running old scripts. Remove the path with `rmpath(fullfile(pwd,'setup','compat'))` when finished. The internal helper `libis_command` was removed.

For the legacy functions `libis_copy`, `libis_enable`, `libis_install_user`, `libis_uninstall`, `libis_setup_user` and `libis_update`, a final destination of `''` or `""` means the argument was omitted. With `libis`, omit that argument entirely. For example, `libis_copy('macos-brew','')` corresponds to `libis('copy','macos-brew')`.

Check `which libis -all` and `whos libis` for conflicting functions or variables. Save any conflicting variable under another name as needed and confirm that MATLAB selects `libis.m` in the intended source root.

**Automation from the source root**

As an alternative to the [platform commands](../README.md#automatic-matlab), select the source root as the MATLAB current folder and choose one line. Substitute your profile for macos-brew and the latest stable release verified just before building for R2026b. Only `libis('start')` runs entirely in the current session. Other commands require Python and permission to launch separate instances of the same MATLAB. Disable automatic startup, save work and restart before building, running combined setup, updating or removing a copy.

```matlab
libis('build','macos-brew','R2026b')
libis('start')
libis('enable','macos-brew')
libis('copy','macos-brew')
libis('install','macos-brew')
libis('setup','macos-brew','R2026b')
libis('update','macos-brew','R2026b')
libis('status','macos-brew')
libis('disable','macos-brew')
libis('uninstall','macos-brew')
```

|MATLAB action (arguments omitted)|Operation and effect on this session|
|---|---|
|`build`|Build in another process and load in this session too|
|`start`|Load in this session only|
|`enable`|Register a root for future sessions|
|`copy`|Create a runtime copy|
|`install`|Copy and register for future sessions|
|`setup`|Build, copy and register|
|`update`|Update the copy and check a fresh startup if registered|
|`status`|Inspect a newly started process|
|`disable`|Disable automatic loading for future sessions|
|`uninstall`|Remove a disabled copy|

Use `which multi_mex -all` and `libis_check` for the location and operation in the current MATLAB session. Registration and removal of startup settings leave the current search path unchanged.

Append an absolute destination to the corresponding copy, install, setup, update, enable, start or uninstall function to select another location.

- macos-brew and linux use Ninja. macos uses Unix Makefiles and defaults to $HOME/local. Set GMP_ROOT and MPFR_ROOT as needed. MSVC uses Visual Studio 2022 and VCPKG_ROOT. MSYS2 uses the matching shell and Ninja. Launch MATLAB from the prepared terminal to inherit the environment.
- Startup requires one personal userpath under your home outside the source tree. Resolve manual entries or multiple startup.m files first. A sibling startup-*.bak preserves the existing UTF-8 file before editing. Failed restart checks trigger restoration. For conflicts compare the backup with the current version and retain your edits when restoring. If registration is unavailable, use an explicit new copy destination and `libis('start',destination)`.
- Logs are in ~/.libis/logs and copy receipts in ~/.libis. Only unchanged copies created by automation can be removed. Close other sessions and disable startup before removal. For startup issues check actual search paths in step 7.9.4. The launcher waits up to 120 seconds for desktop or console initialization. Check the window before retrying a timeout.

Activation with `libis('start')` or `libis('build',...)` removes the temporary `setup/` path when it finishes. The paths needed for calculations remain available. A pre-existing `setup/` path and a user-added `setup/compat/` path are preserved. Failed activation restores the previous search path and activation information. Run `libis_unsetup` in the active installation before switching versions. Remove any compatibility path you added for the old version.

**Migration and recovery**

If the environment is unambiguous, omit the profile as in `libis('status')` or `libis('build','R2026b')`. Include the profile when specifying a destination, except for `libis('start',destination)`, which takes just the absolute path. These examples use macos-brew. Choose an existing parent outside the source and run each line only when needed.

```sh
./setup/macos-brew.sh install --dest "$HOME/libis-local"
./setup/macos-brew.sh status
./setup/macos-brew.sh update --release R2026b --dest "$HOME/libis-local"
./setup/macos-brew.sh disable
./setup/macos-brew.sh uninstall --dest "$HOME/libis-local"
```

<a id="update-session"></a>

**Updating a registered copy from MATLAB**

These examples use macos-brew. Choose the block for your copy. Run only line 1 from the source root, save your work and exit MATLAB. Restart without automatic loading. From the source root, run line 2 and only if it succeeds run line 3 to register the copy again. Restart and run `libis_check`.

**Default copy**

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b')
libis('enable','macos-brew',fullfile(userpath,'libis'))
```

**Custom copy** After restarting, set `destination` to the absolute path of the copy to update. Use the same `destination` as the fourth argument of `update` on line 2 and the third argument of `enable` on line 3.

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b',destination)
libis('enable','macos-brew',destination)
```

If special ACLs or other permissions cannot be preserved, use manual setup in step 7.9.4. Repeat the same update after an interruption. Recovery confirms completion or restores the old copy only when the inventories and receipt agree. After rollback review the result before updating again. If uncertain, keep the recovery directory and .pending file and review the instructions below.

<a id="input-checks"></a>

**Input checks before MATLAB starts**

The terminal commands `setup`, `build`, `update`, `copy` and `install` check the runtime and source manifests before starting MATLAB, including with `--check`. The `--dry-run` option only displays arguments. Offline recovery of an interrupted update takes precedence.

If verification stops, check the reported file and manifest names. Keep personal tests outside the source tree. Restore missing or changed distribution files from a trusted copy of the same revision. Keep the manifests and any pending installation record intact, then retry the original command. To check inputs alone, run `python3 -B cmake/distribution/master.py verify --build-inputs` from the source root. On Windows use `python` in place of `python3`.

<a id="initial-recovery"></a>

**Recovering an interrupted first installation**

1. Stop the previous operation and close MATLAB. Keep the same source, MATLAB release, CPU and destination. Repeat the same `copy`, `install` or `setup` from the terminal with the original `--release` and `--dest` choices. `--check` does not resume installation.
2. A matching inventory allows reuse. `copy` repeats the load check. `install` and `setup` check startup settings and test in another process. An interrupted build in `setup` may build again. The launcher removes `.pending` after final checks.
3. An unverified copy or a changed copy, receipt or startup.m stops recovery. Preserve the existing files, records in `~/.libis` and the reported `startup-*.bak`. Compare versions and keep personal edits. If the copy cannot be verified, choose a fresh location with `--dest` instead of overwriting it.

Before registration, startup.m must match its original state. Only during the write can either state be resumed. After registration, only the registered contents are accepted. Restoring the backup or deleting an automatically created file then stops recovery without re-registering it.

If the startup check fails while resuming `install` or `setup` and the program automatically restores startup.m, check the log, resolve the cause and rerun the same command. If startup.m did not exist before registration, the program removes the file it created. If the rollback itself is interrupted, rerun the same command. When the startup file matches either recorded state, the program reuses the validated copy and checks startup again.

Recovery stops for missing fields or inconsistent actions, phases, releases, CPUs, paths or inventories. A missing or changed `startup-*.bak` created during registration also stops recovery. Keep the record intact and check the original arguments and backup. If verification is impossible, use a new destination.

**Interrupted update or removal.** Close MATLAB and repeat the same `update` or `uninstall` from the terminal. If the default location is ambiguous, pass the original absolute path with `--dest`. For a known destination the launcher checks the journal before looking for build tools. Use `--check` for inspection only. Recovery stops after preserving or restoring the previous copy. Review it before retrying. Partial removal never resumes automatically. Keep the reported recovery folder, receipt and `.pending` file, and save personal files separately. For a fresh installation choose a different unused destination.

1. Before migration, back up startup.m, remove only your manual libis block and restart. After registration check active, setup and gateway in status. Run `libis_check` in a reopened MATLAB session too.
2. Close other sessions before updating. Startup settings remain unchanged. A failed switch check restores the old copy. After success keep previous in the reported recovery directory until verified. After interruption compare that directory, the destination and the .pending record under ~/.libis. Do not overwrite the destination manually. Avoid overwriting a receipt mismatch. Consider installing to a fresh path.
3. To restore startup, close MATLAB, save the current file separately and restore the reported startup-*.bak contents to startup.m. Merge subsequent edits after review. Preserve files in the reported recovery directory after a failed removal. Successful removal leaves sources, logs, backups and update recovery directories intact.

**Before rebuilding**

Save work, disable automatic startup.m configuration and restart before rebuilding. An active libis session blocks make. Preserve any recovery path printed after a failed restore.

On macOS, check which tools MATLAB actually runs. Its shell may select a different CMake from the terminal. Compare the paths and CMake version below with the terminal used to configure GMP_ROOT and MPFR_ROOT.

```matlab
system('command -v cmake && cmake --version && command -v python3')
getenv('GMP_ROOT')
getenv('MPFR_ROOT')
```

On macOS set `MATLAB_APP` in the launch terminal to the absolute path of the installed .app bundle. For example, enter `MATLAB_APP=` and drag the app from Finder onto the command line before pressing Return.

If the shell overrides PATH, launch a fresh session from the configured terminal with `SHELL=/bin/sh "$MATLAB_APP/bin/matlab" -nodesktop`. Recheck the paths. To override automatic dependency discovery pass the same options to libis_build_check and make.

Check the latest stable MathWorks release immediately before building. Exclude prereleases. Use CMake, C11, matching GMP and MPFR development packages and the platform toolchain (Xcode on macOS). Confirm `system('cmake --version')` succeeds. Set GMP_ROOT and MPFR_ROOT before launching if needed. Replace the example release below.

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
addpath(fullfile(root,'matlab'))
stable = 'R2026b'; % Replace with the verified latest stable release
which make -all
% Confirm matlab/make.m is first
```

<a id="build-options"></a>

**Choose one configuration.** Use your own paths. On macOS without Homebrew start MATLAB from the terminal with PATH, GMP_ROOT and MPFR_ROOT set and choose Unix Makefiles.

Default detection

```matlab
opt = struct();
```

macOS / Unix Makefiles

```matlab
prefix = fullfile(getenv('HOME'),'local');
opt = struct('Generator','Unix Makefiles','GMP_ROOT',prefix,'MPFR_ROOT',prefix);
```

Ninja

```matlab
opt = struct('Generator','Ninja','GMP_ROOT','/opt/gmp','MPFR_ROOT','/opt/mpfr');
```

Windows / Visual Studio + vcpkg

```matlab
opt = struct('Generator','Visual Studio 17 2022','CMAKE_TOOLCHAIN_FILE','C:/vcpkg/scripts/buildsystems/vcpkg.cmake','VCPKG_TARGET_TRIPLET','x64-windows');
```

Ninja accepts CMAKE_C_COMPILER. make runs libis_build_check(opt,api) first. Preserve INPUTS.json and DELIVERY.json in deliveries.

**Check prerequisites without building a MEX**

At the MATLAB prompt, confirm that this tree's matlab/make.m appears first. Run the check with the options selected above. Stop unless you see `Build prerequisites OK`.

```matlab
libis_build_check(opt)
```

For an alternative check with Ninja run `python3 -B cmake/distribution/master.py check --matlab --matlab-bin /path/to/matlab --cmake-arg=-GNinja` from the root. Add `--cmake-arg=-DGMP_ROOT=/path/to/gmp` and MPFR_ROOT if needed. Use python on Windows. With no MEX, expect Build prerequisites OK and exit 3. Exit 2 indicates missing MATLAB or bad arguments, 1 a failed check.

Match the generator and dependency paths to opt. Return to MATLAB for the build. The shell check does not set root, stable or opt in MATLAB.

**Build the MEX**

Run once in the same MATLAB session. Expect `libis doctor OK`.

```matlab
make('R2018a',stable,opt)
```

Keep build/mex-<release>-<extension>-<API>/libis-local-build.json private as local build evidence. It records UTC creation time, MATLAB release and version, extension, CPU architecture, API, C compiler, runtime GMP and MPFR versions, and gateway and class hashes. Do not include contract details or file paths. Exclude this record and build/ from deliveries.

Set stable from the official release or LIBIS_MATLAB_STABLE for automation. A mismatched, missing or prerelease version stops the build. Each run stages fresh output and preserves the old MEX on failure.

On macOS and Linux make links the selected shared libraries in libis-deps. After updating or moving dependencies, restart and rebuild. Keep local output private.

make builds C and MEX and checks them in this session. Method III alone builds only C. To restart, set root to the same absolute path.

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor
```

`local` looks in build/mex-<release>-<extension>-<API> or its Release child. Rebuild after source changes.

### Optional copy after a local source build

After building or activating the local MEX, copy just the local runtime into a **new** subfolder on this computer. Keep the source tree for rebuilding. Use a single existing userpath outside the source tree or set destination to a new absolute path under an existing parent. Do not copy matlab/ alone.

```matlab
assert(~isempty(userpath) && isfolder(userpath))
destination = fullfile(userpath,'libis');
libis_install(destination)
```

If userpath is empty or has multiple entries, use this block instead. Replace the path with a new folder outside the source tree under an existing writable parent. On Windows use a drive path such as C:/work/libis-local.

```matlab
destination = '/absolute/path/to/libis-local';
libis_install(destination)
```

Requires the JVM and a local build. The installer copies the active MEX, class, functions, verification data, samples, tests and notices. GMP and MPFR must remain installed. Existing destinations are rejected. No startup settings change. Keep this copy private.

Restart without the old setup. Set root to the new location and run the local setup and diagnostics again. Keep the same MATLAB release and API.

<!-- common section -->

### Check your own script

The source tree contains a [standalone project](../samples/matlab/project/README.md).

Confirm `libis OK` and the absolute MEX path. Run this in your own .m file and check the results.

```matlab
set_default_prec(128)
x = multi('0.25');
disp(sin(x).^2 + cos(x).^2)
disp(trace(multi([1 2;3 4])))
```

### Restarting, updating, reverting and removing

Check `userpath` and `which startup -all` first. Edit only your personal startup file. Keep one setup block for the active installation and remove it before rebuilding. Restart outside libis and check `which multi_mex -all` and `libis_doctor`.

- Configure manually each time or insert the following once in your personal startup.m, preserving existing settings. Use the same libis_setup arguments as in the manual setup for your installation. Avoid genpath and multiple versions.
- Extract updates separately, test paths and results in a fresh session and switch startup.m only after checking them. To revert select the previous directory and restart.
- Remove only the added setup and corresponding saved paths. Restart and check `which multi_mex -all`. Save personal code before removing any dedicated installation folder.

```matlab
libisRoot = '/absolute/path/to/libis';
libisBin = fullfile(libisRoot,'matlab','bin');
if isappdata(0,'libisActiveGateway')
    active = getappdata(0,'libisActiveGateway');
    assert(strcmp(active.base,libisBin),'Detach the other version with libis_unsetup')
    libis_check
    clear active
else
    addpath(libisBin)
    libis_setup('local','R2018a')
end
clear libisRoot libisBin
```

Save and clear multi objects before calling `libis_unsetup` to detach the current session. Startup settings remain.

<!-- local move -->

**Moving or replacing a local runtime**

1. Save work, back up personal scripts and disable the old startup block. Restart MATLAB outside both installations.
2. On the same computer, activate the original local build and run `libis_install(destination)` with a new absolute path. For a changed platform or MATLAB release, rebuild from source first.
3. Restart, select the new root and run `which multi_mex -all`, `libis_doctor` and the calculation above. Update startup only after success. If it fails, restore the old root and restart.
4. To uninstall, remove the marked setup block and saved libis paths. Restart and verify that the old path is absent. Remove only the unused dedicated runtime folder. Keep userpath, unrelated startup commands, shared dependencies and personal files.

<!-- end local move -->

### Troubleshooting

|Symptom|Action|
|---|---|
|Missing libis_setup|Confirm matlab/bin lies under root and repeat addpath.|
|libis:identity / libis:unusable|Check the platform and restore the entire installation from the same revision. Never mix files from different versions.|
|libis:missing|Check release, mexext and location. Build from complete sources if unavailable.|
|libis:destination|Use a new absolute path outside the source tree. Only its parent should exist and must be writable. Avoid links.<!-- local only -->|
|Empty or multiple userpath entries|Set destination explicitly. To start manually use the active root and its matlab/bin folder.<!-- local only -->|
|libis:local|Activate the matching local source build. A copied runtime cannot act as the build tree.<!-- local only -->|
|libis:shadow or wrong version|Check which multi -all, which multi_mex -all and which libis_setup -all, including files in the current folder. Remove stale paths and restart.|
|Invalid MEX-file|Check CPU, dependencies, Windows DLLs, PATH and compiler compatibility.|
|CMake configuration failed|Check CMake, compiler, GMP, MPFR, complete sources and write access. Use a fresh cache.<!-- local only -->|

<!-- instructions end -->



[BUILD](BUILD.md) · [DISTRIBUTION](DISTRIBUTION.md) · [INSTALL](INSTALL.md)

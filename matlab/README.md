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

In MATLAB, omit the leading `--` on options. Older calls still work. Keep `--` in the shell.

Run `libis('setup')` from the source root to detect the current MATLAB release. Interactive MATLAB asks for a parent in the desktop or console. As with the six scripts, use `libis('copy','parent',folder)` for a parent or `dest` for an exact destination. Pass options and values separately. Only setup, copy and install accept `overwrite`. Use `check` for preflight or `dry-run` for argument inspection.

**Choose a destination.** On all six platforms, `setup`, `copy` and `install` use `libis/1.1.0` under the selected parent. Selecting libis or its current version folder avoids duplicate components. `--gui` opens a folder picker. Without a picker or in the terminal, enter an absolute path, press Enter for MATLAB userpath or type q to cancel. Without an explicit destination, `--batch` and MATLAB -batch sessions use `userpath/libis/1.1.0` without prompting.

**Use `--parent` for an existing parent directory.** On macOS, run either command from the source root. The first targets `~/Documents/MATLAB/libis/1.1.0` and the second targets `~/MATLAB-Drive/libis/1.1.0`.

```sh
./setup/macos-brew.sh setup --batch --parent "$HOME/Documents/MATLAB" --check
./setup/macos-brew.sh setup --batch --parent "$HOME/MATLAB-Drive/libis" --check
```

`--check` runs a preflight only. Verify the printed `Copy destination`, then repeat the same command without `--check` to install. If you install both copies, the last successful `setup` determines the selection.

**For an exact destination**, replace the parent option and its argument with, for example, `--dest "$HOME/MATLAB-Drive/libis/1.1.0"`. No version is appended. Use the same final path for custom updates and removals. If you see `Not a recognizable libis runtime copy.`, check whether you passed a parent directory to `--dest`. Leave existing files in the parent directory intact.


Run `libis('setup')` at the source root and choose a destination. **Setup replaces libis.m and libis.json in userpath without prompting.** Save any files you need first.

Put `libis('start')` at the top of your code. For automatic startup, optionally put the same line in your startup.m. Setup leaves startup.m untouched. Remove any old registration yourself.

The last successful `setup` or `select` sets `root` in `libis.json`. Keep separate copies locally and on MATLAB Drive. Only the selected tree is searched for the newest compatible numbered version, including development versions. Unnumbered destinations are fixed. Both copy and install leave the selection unchanged. Repeated starts reread the setting and reuse the active copy.

**Switch or delete an existing copy.** Save work, clear multi values and run libis('stop'). Use interactive MATLAB in the source root. Supply absolute paths or omit the path to choose a folder.

```matlab
libis('select',folder,'check')
libis('select',folder)
libis('purge',destination,'check')
libis('purge',destination)
```

Choose the libis parent of numbered versions or a fixed runtime. In MATLAB, ordinary `select` checks the receipt, MEX, runtime and dependencies statically without launching another MATLAB. An unchanged selection returns immediately after inspection. For a change, note the previous settings and type select to replace only userpath/libis.json without building or copying. Run setup first if the launcher differs from the source.

Static checks cannot guarantee a successful load. Use `check` in MATLAB or `--check` in the shell. For select, this tests loading and arithmetic in another MATLAB without changing the selection. Keep the previous copy until libis('start') and libis('status') confirm the intended runtime. On failure, save work, temporarily remove the startup.m activation line and restart if necessary, then select the previous folder and profile from the source root. There is no automatic rollback.

For purge, close other sessions and specify the final directory of one unselected recorded copy. Check the displayed path. Typing purge permanently deletes that copy and its receipt. Deletions may propagate to other devices through sync. Selected trees, unrecorded copies and modified copies are protected. Linux requires fuser to check MEX usage. Press Enter to cancel either action. Use `check` in MATLAB or `--check` in the shell for inspection only.

Use `libis('start')` at the top of a function and `libis('stop')` to deactivate. Both are silent on success. `libis('start','verbose')` and `libis('stop','verbose')` report the resulting state and paths in the same format as `libis('status')`. Stopping preserves the selection.

Starting a local build from source keeps the launcher available after changing folders. Stop removes the source root only if activation added it.

**Help.** From the source root, run your setup script with `help` for commands and examples. Use `help full` for all options, or `help ja full` for Japanese. The aliases `--help` and `-h` also work. In MATLAB, use `libis('help','full')`.

**Session status.** `libis('status')` reports the current session. From source, `libis('status','fresh')` and the script's `status --fresh` inspect a separate MATLAB session.

The script's `status` checks a fresh MATLAB and reports JSON. Use `status --summary` for state and paths, or `start --selected --summary` to display them after activation. The script-only `--summary` option cannot be combined with `--check`. Use `--verbose` for diagnostic logs. Interactive status checks the session it opens. Run `libis('stop')` in that session to deactivate.

In interactive MATLAB, changing folders keeps the launcher available until `libis('stop')`. If the new folder contains another libis.m, inspect `which libis -all` before continuing. A standalone `build --check` detects and verifies the release in one MATLAB process.

**Switch between installed copies in a terminal.** Run either command from the source root in an interactive terminal. For paths with spaces, use double quotes and `$HOME`, as in `"$HOME/My Drive/libis"`.

```sh
./setup/macos-brew.sh select ~/MATLAB-Drive/libis
./setup/macos-brew.sh select ~/Documents/MATLAB/libis
```

`select PATH` is equivalent to `select --console --dest PATH`. Put the absolute path immediately after `select`. Review the target and type `select` without quotes to confirm, or press Enter to cancel. Append `--check` to test loading without changing the selection.

**Delete a copy from the terminal.** Preview the target with `purge --check --dest PATH`. Use the final directory of one unselected copy. To delete it, run `purge --console --dest PATH` and type `purge` without quotes at the prompt. Press Enter to cancel.

The shell commands `select` and `purge` launch MATLAB to identify the environment. With `--console` and no path, the script prompts for an absolute path. Repeat the check if the environment or target changes while you review it.

**Start MATLAB from the terminal.** By default, `start` uses the source tree. Use `start --selected --console` for an interactive session with the copy selected in `userpath/libis.json`. Do not combine `--selected` and `--dest`. The retired commands `enable` and `disable` display migration instructions even with `--dry-run`.


**From the terminal**

Choose one command from the source root. Each row is independent. The setup, build and update scripts detect the release of the selected MATLAB. An explicit --release takes precedence over LIBIS_MATLAB_STABLE, which overrides detection. Use --matlab to select an executable when several are installed. MSYS2 support is experimental.

**macos-brew**

|Action|Command|
|---|---|
|setup|`./setup/macos-brew.sh setup --release R2026b --gui`|
|build|`./setup/macos-brew.sh build --release R2026b --batch`|
|start|`./setup/macos-brew.sh start --gui`|
|copy|`./setup/macos-brew.sh copy`|
|install|`./setup/macos-brew.sh install`|
|update|`./setup/macos-brew.sh update --release R2026b --gui`|
|uninstall|`./setup/macos-brew.sh uninstall`|
|status|`./setup/macos-brew.sh status`|

**macos**

|Action|Command|
|---|---|
|setup|`./setup/macos.sh setup --release R2026b --gui`|
|build|`./setup/macos.sh build --release R2026b --batch`|
|start|`./setup/macos.sh start --gui`|
|copy|`./setup/macos.sh copy`|
|install|`./setup/macos.sh install`|
|update|`./setup/macos.sh update --release R2026b --gui`|
|uninstall|`./setup/macos.sh uninstall`|
|status|`./setup/macos.sh status`|

**linux**

|Action|Command|
|---|---|
|setup|`./setup/linux.sh setup --release R2026b --gui`|
|build|`./setup/linux.sh build --release R2026b --batch`|
|start|`./setup/linux.sh start --gui`|
|copy|`./setup/linux.sh copy`|
|install|`./setup/linux.sh install`|
|update|`./setup/linux.sh update --release R2026b --gui`|
|uninstall|`./setup/linux.sh uninstall`|
|status|`./setup/linux.sh status`|

**windows-ucrt64**

|Action|Command|
|---|---|
|setup|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|build|`./setup/windows-ucrt64.sh build --release R2026b --batch`|
|start|`./setup/windows-ucrt64.sh start --gui`|
|copy|`./setup/windows-ucrt64.sh copy`|
|install|`./setup/windows-ucrt64.sh install`|
|update|`./setup/windows-ucrt64.sh update --release R2026b --gui`|
|uninstall|`./setup/windows-ucrt64.sh uninstall`|
|status|`./setup/windows-ucrt64.sh status`|

**windows-clang64**

|Action|Command|
|---|---|
|setup|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|build|`./setup/windows-clang64.sh build --release R2026b --batch`|
|start|`./setup/windows-clang64.sh start --gui`|
|copy|`./setup/windows-clang64.sh copy`|
|install|`./setup/windows-clang64.sh install`|
|update|`./setup/windows-clang64.sh update --release R2026b --gui`|
|uninstall|`./setup/windows-clang64.sh uninstall`|
|status|`./setup/windows-clang64.sh status`|

**windows-msvc**

|Action|Command|
|---|---|
|setup|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|
|build|`.\setup\windows-msvc.ps1 build --release R2026b --batch`|
|start|`.\setup\windows-msvc.ps1 start --gui`|
|copy|`.\setup\windows-msvc.ps1 copy`|
|install|`.\setup\windows-msvc.ps1 install`|
|update|`.\setup\windows-msvc.ps1 update --release R2026b --gui`|
|uninstall|`.\setup\windows-msvc.ps1 uninstall`|
|status|`.\setup\windows-msvc.ps1 status`|

<a id="compatibility"></a>

**Name conflicts**

Run `libis('help')` from the source root to list operations. In interactive MATLAB, `libis('copy','macos-brew')` prompts for a parent. Use `libis('copy','macos-brew','batch')` to use the default without prompting.

Check `which libis -all` and `whos libis` for conflicting functions or variables. Save any conflicting variable under another name as needed and confirm that MATLAB selects `libis.m` in the intended source root.

**Automation from the source root**

As an alternative to the [platform commands](../README.md#automatic-matlab), select the source root as the MATLAB current folder and choose one line. Replace macos-brew with your profile. Omit R2026b to detect the release or specify the release of the running MATLAB. `libis('start')` runs entirely in the current session. The management commands require Python and permission to launch separate instances of the same MATLAB. Disable automatic startup, save work and restart before building, running combined setup, updating or removing a copy.

```matlab
libis('build','macos-brew','R2026b')
libis('start')
libis('copy','macos-brew')
libis('install','macos-brew')
libis('setup','macos-brew')
libis('setup','macos-brew','overwrite')
libis('update','macos-brew','R2026b')
libis('status','macos-brew')
libis('uninstall','macos-brew')
```

|MATLAB action (arguments omitted)|Operation and effect on this session|
|---|---|
|`build`|Build in another process and load in this session too|
|`start`|Load in this session only|
|`copy`|Create a runtime copy|
|`install`|Copy without changing selection|
|`setup`|Build, copy and select|
|`update`|Update the copy and check a fresh startup if registered|
|`status`|Inspect this session. Use `libis('status','fresh')` or a profile to inspect a new MATLAB process.|
|`uninstall`|Remove an unchanged managed copy after clearing startup references|

Repeating setup, copy or install from MATLAB or a terminal replaces the current MEX and refreshes only necessary records and links (ignoring timestamp-only differences) when matlab/runtime.sha256 matches. Use `overwrite` in MATLAB or `--overwrite` in the shell to replace all supplied files. Replaced files remain under previous in the printed recovery folder. After interruption preserve the .pending record and recovery folder for inspection. Manual copies and user additions are not enrolled for automatic removal.

Use `which multi_mex -all` and `libis_check` for the location and operation in the current MATLAB session. Use libis('stop') before switching to another tree.

Append an absolute destination to the corresponding copy, install, setup, update, start or uninstall function to select another location.

- macos-brew and linux use Ninja. macos uses Unix Makefiles and defaults to $HOME/local. Set GMP_ROOT and MPFR_ROOT as needed. MSVC uses Visual Studio 2022 and VCPKG_ROOT. MSYS2 uses the matching shell and Ninja. Launch MATLAB from the prepared terminal to inherit the environment.
- Use one writable userpath under your home outside the source tree.
- Logs are in ~/.libis/logs and copy receipts in ~/.libis. Only unchanged copies created by automation can be removed. Close other sessions and disable startup before removal. For startup issues check actual search paths in step 7.9.4. The launcher waits up to 120 seconds for desktop or console initialization. Check the window before retrying a timeout.

Activation with `libis('start')` or `libis('build',...)` removes the temporary `setup/` path when it finishes. The paths needed for calculations remain available. Existing paths, including a previously added `setup/`, are preserved. Failed activation restores the previous search path and activation information. Run `libis('stop')` in the active installation before switching versions.

The legacy wrappers have been removed. Remove the compatibility folder from old path settings and pass the action to `libis`. Omit an optional destination instead of passing an empty string. From the source root, use `libis('start',pwd)` to select the source build explicitly or `libis('status','auto')` to check a separate process. Use `libis('status')` to inspect the current session.

**Migration and recovery**

If the environment is unambiguous, use `libis('status','auto')` or `libis('build','R2026b')`. With MATLAB options `parent` or `dest` (shell `--parent` or `--dest`) you may omit the profile. Include the profile for a positional destination, except for `libis('start',destination)`, which takes just the absolute path. These examples use macos-brew. Choose an existing parent outside the source and run each line only when needed.

```sh
./setup/macos-brew.sh install --dest "$HOME/libis-local"
./setup/macos-brew.sh status
./setup/macos-brew.sh update --release R2026b --dest "$HOME/libis-local"
./setup/macos-brew.sh uninstall --dest "$HOME/libis-local"
```

<a id="update-session"></a>

Temporarily remove the start line from your startup.m, save your work and restart. From the source root choose either the default or custom destination.

```matlab
libis('update','macos-brew','R2026b')
```

For a custom copy pass its absolute version directory as the fourth argument of `update`.

```matlab
libis('update','macos-brew','R2026b',destination)
```

Restore the optional startup line after success. For one session use `libis('start',destination)` from the source root.

<a id="input-checks"></a>

**Input checks before MATLAB starts**

The terminal commands `setup`, `build`, `update`, `copy` and `install` check the runtime and source manifests before starting MATLAB, including with `--check`. The `--dry-run` option only displays arguments. Offline recovery of an interrupted update takes precedence.

If verification stops, check the reported file and manifest names. Keep personal tests outside the source tree. Restore missing or changed distribution files from a trusted copy of the same revision. Keep the manifests and any pending installation record intact, then retry the original command. To check inputs alone, run `python3 -B cmake/distribution/master.py verify --build-inputs` from the source root. On Windows use `python` in place of `python3`.

<a id="initial-recovery"></a>

**Recovering an interrupted first installation**

1. Stop the previous operation and close MATLAB. Keep the same source, MATLAB release, CPU and destination. Repeat the same `copy`, `install` or `setup` from the terminal with the original `--release` and destination options (`--parent` or `--dest`). `--check` does not resume installation.
2. Check the copy and receipt. Preserve .pending after interruption. Review legacy startup.m and startup-*.bak yourself. Old registration journals are not migrated automatically.

After a failed load check, review `~/.libis/logs` and correct the cause before retrying. The launcher checks the recorded copy before reusing it. Only `setup` selects the copy. None of these commands edits or restores `startup.m`.

**MATLAB Drive.** Build checks recognize UUIDv4 markers in the source tree. For runtime inventories, an ancestor must also have a valid `.MATLABDriveTag`. Each marker must be a regular file with one link containing exactly 36 bytes of UUIDv4 text. Keep tags in place. If verification fails, check for missing or modified files, other hidden files and invalid tags. Preserve the receipt and `.pending` if differences remain.

During rollback, removal or recovery, the launcher can remove a verified tag from an otherwise empty directory being retired. After repeated regeneration or partial deletion, stop and preserve the recovery directory. Deletions can sync to other devices.

**Interrupted update or removal.** Close MATLAB and repeat the same `update` or `uninstall` from the terminal. If the default location is ambiguous, pass the original absolute path with `--dest`. For a known destination the launcher checks the journal before looking for build tools. Use `--check` for inspection only. Recovery stops after preserving or restoring the previous copy. Review it before retrying. Partial removal never resumes automatically. Keep the reported recovery folder, receipt and `.pending` file, and save personal files separately. For a fresh installation choose a different unused destination.

Close other sessions before updating. Preserve previous and .pending until recovery has been checked.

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

In a fresh MATLAB session, change to the copied root (for example `libis/1.1.0/`) and run the included `libis.m` as shown below. An existing userpath/libis.json takes priority. Otherwise numbered folders select the newest compatible sibling. A custom unnumbered folder uses only its own runtime. Keep the source tree for installation and rebuilds. To upgrade an older copy, use `--overwrite` from source.

```matlab
libis('start')
libis('status')
libis('stop')
```

After `setup`, to start the selected copy automatically, add `libis('start')` to your own startup.m.

<!-- common section -->

For a low-level manual check only, add the target matlab/bin to the path in an inactive session and run the following.

```matlab
    libis_setup('local','R2018a')
```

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

After setup, optionally add just this line to your startup.m. Remove it to disable automatic startup.


```matlab
libis('start')
```

Save and clear multi objects before calling `libis_unsetup` to detach the current session. Startup settings remain.

<!-- local move -->

**Moving or replacing a local runtime**

1. Save work, back up personal scripts and disable the old startup block. Restart MATLAB outside both installations.
2. On the same computer, activate the original local build and run `libis_install(destination)` with a new absolute path. For a changed platform or MATLAB release, rebuild from source first.
3. Restart, select the new root and run `which multi_mex -all`, `libis_doctor` and the calculation above. Update startup only after success. If it fails, restore the old root and restart.
4. To uninstall, remove your startup line or any legacy setup block and saved libis paths. Restart and verify that the old path is absent. Remove only the unused dedicated runtime folder. Keep userpath, unrelated startup commands, shared dependencies and personal files.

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

## Verification

```matlab
addpath('test/matlab')
test_multi_binaries
```

The test runs the packaged gateways for the current MATLAB release and CPU, or the local gateways under build/ if no packaged gateway matches. It checks gateway operations, records, dispatch, elementary methods and eight examples.

<a id="drive-start"></a>
## Start a registered version on MATLAB Drive

In this example, **1.1.0** is the default. Selecting **1.2.0-dev.1** leaves the default unchanged. The release and development folders are siblings.

```text
libis/
├── 1.1.0/
├── 1.1.0-dev.1/
└── 1.2.0-dev.1/
```

Build the MEX files and register each version on each computer. A synchronized folder still requires a local approval profile. The examples use the launcher in `.libis` under your home directory. Adjust `localDir` for a custom installation. Keep the shared tree and MEX directories off the MATLAB path.

Start a fresh MATLAB session without automatic activation and run the following lines.

```matlab
if ispc
    home = getenv('USERPROFILE');
else
    home = getenv('HOME');
end
localDir = fullfile(home,'.libis');
addpath(localDir,'-begin')
```

After adding your local launcher folder (LocalDir) to the path, run the lines you need in MATLAB. Choose one of the two start commands.

- `libis('start')` — Select the latest usable registered version
- `libis('start','1.2.0-dev.1')` — Use the approved development version for this session
- `libis('status')` — Inspect this session
- `libis('stop')` — Detach after saving and clearing multi values

A visible registration takes precedence even at the source root. With source alone, start uses the local build. At the source root use `libis('start',destination)` with an absolute path for explicit selection or `libis('status','auto')` for a fresh-session check.

**Version selection**  Run one command from the table.

| Version | Command |
|---|---|
| 1.1.0 | `libis('start','1.1.0')` |
| 1.1.0-dev.1 | `libis('start','1.1.0-dev.1')` |
| 1.2.0-dev.1 | `libis('start','1.2.0-dev.1')` |

**Automatic startup**  Add the local launcher directory and call `libis('start')`. This checks approved versions in the same order as manual startup. s.nextVersion is a candidate before verification. Check s.version for the actual selection.

**Verification and recovery**  In `s=libis('status')`, s.version is the active version, s.defaultVersion the default and s.buildId the build ID. This does not check synchronization. For conflict inspect `which libis -all` and `which multi_mex -all`. For cleanupPending save your work and restart. Use `libis('start','Profile',file)` for a trusted profile. Add Work, Target and API as needed. Back up LocalDir before migration. Use a fresh LocalDir on conflict. To recover, close MATLAB and restore the previous set together.

**Return to the default**  Remove any direct activation call, restart MATLAB, set the path as above and run `libis('start')`. Use `libis_doctor` to check either startup method.

Use `libis('start',versionName)` for an explicit version. There is no intermediate `work/` directory. To use a registered version, skip `install_libis`, `update_libis` and `promote_libis`. Promotion replaces the contents of the default release.

## Private multi-machine runtime

These steps cover legacy format 1. For numbered folders, use the [registered version instructions](#drive-start).

Use the same full source revision on each computer. First build and activate its own MEX with make or accept_gateway. Run the following from the source root, substituting the actual variant (for example msvc on Windows). Keep the matching GMP and MPFR available locally.

```matlab
addpath(fullfile(pwd,'setup'))
root = fullfile(matlabdrive,'libis','trial','matlab');
if ~isfolder(root), mkdir(root); end
pin = libis_shared('publish',root,'v1','appleclang','R2018a');
libis_unsetup
profileFile = fullfile(prefdir,'libis-v1.mat');
libis_shared('profile',root,pin,profileFile);
libis_shared('status',profileFile)
libis_shared('start',profileFile);
libis_check
libis_shared('stop')
```

One machine creates the common generation. Wait for all files including versions/v1/COMMON_READY on the next machine. Use one writer per release, extension, variant and API. Publish updates under a new generation and profile name. Incomplete transfers must finish before retrying. Preserve conflicting generations and publish a fresh one.

On subsequent starts add the trusted local setup directory to the path and call libis_shared('start',fullfile(prefdir,'libis-v1.mat')). Optionally put only those two commands in the machine's startup.m. Keep approval files local. Never add the sync tree recursively. The launcher verifies and stages a private snapshot. Clear multi variables before libis_shared('stop') and restart MATLAB before switching class versions. No startup file, sync settings or prior generations are changed.

If `matlabdrive` is unavailable in a batch session, supply the absolute path to the synchronized folder as root. Subsequent starts use the path stored in the local profile.

## Fixed installation layout (format 2)

Keep the complete source tree and the machine-local launcher directory separate from the installation root. The active tree is root/1.1.0. Sibling drafts such as root/1.2.0-dev.1 are never selected by default. The older versions/<generation> examples above remain available for legacy profiles.

Start a fresh MATLAB without automatic activation. From the source root run addpath('setup'). The interactive install_libis command offers Documents/MATLAB, MATLAB Drive, a parent folder, or an existing installation. An explicit root is always the final destination. For batch use, review the plan before applying it. Set src, root and localDir to separate absolute paths. Use the same source revision on all machines.

```matlab
opt = {'LocalDir',localDir,'Source',src,'Work','1.2.0-dev.1'};
plan = install_libis(root,opt{:},'Action','plan')
q = install_libis(root,opt{:},'Action','apply');
state = libis('start','Work','1.2.0-dev.1','Profile',q.profile);
libis_doctor
libis_shared('stop')
```

The result is pending. For a multi-machine installation specify Required as a cell array of build keys. Move the complete draft manually or wait for full synchronization. One machine at a time may add its build with update_libis('Root',root,opt{:},'Expected',h,'Action','apply'), where h is the independently verified draft hash. Set Target and API explicitly when using an active tested static build with UseActive=true. Use Mode='rebuild' for regeneration, Mode='migrate' with a trusted legacy Profile for a fresh destination, or Mode='attach' with your own verified local profile to register an existing installation. Keep local profiles out of the cloud.

After reviewing test results for every required build, prepare a local JSON report with releaseHash equal to the final candidate hash, approved set to a logical value and results containing key (e.g. bin/R2026b/mexmaca64/appleclang/R2018a), record (the environment READY hash) and stages (the ordered numbers of the stages actually passed). All 17 are required. Only the designated writer promotes a frozen candidate using a matching local draft profile.

```matlab
p = promote_libis('1.2.0-dev.1','Root',root,'LocalDir',localDir, ...
    'Expected',q.releaseHash,'Evidence',reportFile,'Action','apply');
libis('start','Profile',p.profile);
libis_doctor
libis_shared('stop')
```

Keep p.backup for recovery. Add only localDir to the path, then call libis('start') or libis('start','Profile',p.profile). Startup defaults to none. For explicit StartupFile edits choose manual (path), auto (path and libis('start')) or direct (same automatic selection as auto). To restore use rollback_libis('Root',root,'LocalDir',localDir,'Backup',id,'Action','apply'). The default scope is local. For shared recovery specify Scope='shared' and Expected equal to the current release hash. Inspect any recovery.mat left by an interrupted operation before retrying. From a clean session uninstall_libis('LocalDir',localDir,'Action','apply') removes the local registration and retains shared data and backups.

<!-- instructions end -->



[BUILD](BUILD.md) · [DISTRIBUTION](DISTRIBUTION.md) · [INSTALL](INSTALL.md)

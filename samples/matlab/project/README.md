# Your own MATLAB project

[日本語版](README.ja.md)

Copy this folder alone to your workspace and make it the MATLAB current folder.
Use the R2018a API build from source. Only developers testing a saved MEX should pass false as the second argument. Repeat after restarting.

```matlab
setup_shared_libis('/absolute/path/to/libis',true)
my_calculation
libis_unsetup
```

Check for PROJECT_OK. Save work, clear multi objects and restart MATLAB before changing versions.

After `libis_install(destination)`, restart MATLAB without the old setup. Use that absolute destination as the first argument to setup_shared_libis. Keep this project separate from the runtime.

With automatic startup configured, check `which multi_mex -all` and run `my_calculation` directly. Skip setup_shared_libis. To disable startup, remove only the marked block from your personal startup.m and restart MATLAB.

After restarting, return to the copied project directory and repeat the calculation. Expect PROJECT_OK there too.

The sample entry point is `setup_shared_libis`. Start registered versions with `libis('start')`.

## Starting a shared installation

Create a trusted machine-local profile as described in the [MATLAB guide](../../../matlab/README.md). Choose one method. Keep the sync tree off the search path.

### Edit the local startup.m directly

Use a trusted setup directory on each machine. Replace the example path with its absolute path.

```matlab
addpath('/absolute/path/to/libis/setup')
libis_shared('start',fullfile(prefdir,'libis-v1.mat'));
```

### Use the sample setup_shared_libis.m

Call `setup_shared_libis` from this project, or place setup_shared_libis.m next to libis_shared.m on the local machine. The same file runs on all platforms. It checks libis-R<release>-<mexext>.mat beside the launcher first, then libis-v1.mat in prefdir. Use `setup_shared_libis(profileFile)` to specify another local approval file. The original two-argument form is retained.

For example, with both launchers installed under .libis/current in each home directory, run the following code manually or in startup.m.

```matlab
if ispc, homeDir=getenv('USERPROFILE'); else, homeDir=getenv('HOME'); end
addpath(fullfile(homeDir,'.libis','current'))
setup_shared_libis
```

Clear multi variables and call `libis_shared('stop')` before switching. Remove only your own added lines to disable automatic startup.

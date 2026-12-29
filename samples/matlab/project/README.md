# Your own MATLAB project

[日本語版](README.ja.md)

Copy this folder alone to your workspace and make it the MATLAB current folder.
Use the R2018a API build from source. Only developers testing a saved MEX should pass false as the second argument. Repeat after restarting.

```matlab
setup_libis('/absolute/path/to/libis',true)
my_calculation
libis_unsetup
```

Check for PROJECT_OK. Save work, clear multi objects and restart MATLAB before changing versions.

After `libis_install(destination)`, restart MATLAB without the old setup. Use that absolute destination as the first argument to setup_libis. Keep this project separate from the runtime.

With automatic startup configured, check `which multi_mex -all` and run `my_calculation` directly. Skip setup_libis. To disable startup, remove only the marked block from your personal startup.m and restart MATLAB.

After restarting, return to the copied project directory and repeat the calculation. Expect PROJECT_OK there too.

# Packaging and verifying C archives

[日本語版](README.ja.md)

For a new candidate start with [selection and acceptance](SELECTION.md).

C kits marked `reviewed` have undergone a separate review. Evaluation kits remain on hold. Check [notices](../../NOTICE.md) and keep legacy binaries separate.

Review [GMP and MPFR terms](../licenses/README.md) and verify replacement or relinking with the actual dependencies.

## Acceptance before release

Work locally without transmitting artifacts. During development test the affected targets.

1. Record final C and MATLAB commits. Check common headers and source consistency.
2. Build each selected C target as below and retain the archive, ZIP and results for seven samples, two client checks and 17 regression tests.
3. Follow [MEX verification](../../matlab/README.md) for local evaluation only.
4. Compare the README availability table and fallback instructions to actual files and license notices.
5. Record revision, targets, logs and outstanding checks. Exclude prior kits, previews and private materials.

|C coverage|Developer checks|
|---|---|
|All|Follow the complete procedure without deleting target rows.|
|Partial|Include only selected archives and ZIPs in lib/. Match the index and inventory, e.g. `python3 -B cmake/distribution/master.py inventory --available macos/arm64/appleclang`.|
|None|Remove old ledgers, archives and ZIPs from the candidate and use `master.py verify --source-only`.|

Run `python3 -B test/package/provision.py` for local regression.

## Building and reverting one target

Use Git, Python 3.9+, CMake 3.21+, a C compiler and compatible dependency development files.

```sh
store="$PWD/build/releases"
rev=$(git rev-parse HEAD)
name="apple-$rev"
CC=/usr/bin/clang python3 cmake/distribution/release.py build "$store" "$name" \
  --revision "$rev" --target macos/arm64/appleclang --gmp 6.3.0 --mpfr 4.2.2 --cmake-arg=-GNinja
python3 cmake/distribution/release.py select "$store" "$name"
cat "$store/CURRENT"
```

- For Windows file locks, pass `--keep-work PATH` to `build`. Use a new private directory outside the kit. It remains after success or failure. Remove it once the files are unlocked. Never distribute it.
- build extracts the specified commit temporarily and builds Release static. Pass custom paths with `--cmake-arg=-DGMP_ROOT=...`.
- Use unique names and keep each kit/, SHA256SUMS and report. Find the current ZIP under `"$store/$(cat "$store/CURRENT")/kit/dist/"`.
- For all targets follow the packaging procedure. After extracting each ZIP to prefix, run `cmake -S "$prefix/regression" -B regression -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release`, `cmake --build regression --config Release` and `ctest --test-dir regression -C Release --no-tests=error --output-on-failure`.

## Packaging

Run from the repository root with Git and Python 3.9 or later.

```sh
rev=$(git rev-parse HEAD)
out="$PWD/build/candidate-$rev"
python3 cmake/distribution/pack.py --revision "$rev" --inputs lib/dist --output "$out"
(cd "$out" && shasum -a 256 -c SHA256SUMS)
```

- All [targets](targets.txt) are selected by default. For a subset append e.g. `--targets macos/arm64/appleclang`.
- Stage the Release archive under each target in the input directory.
- Packaging does not compile. Match C implementations, headers, source lists and public symbols to the selected revision.
- Keep archives, dist/, SHA256SUMS and both PACKAGES guides together.

## Retrieval after approval

Proceed only after resolving rights for the library and dependencies and receiving explicit publication instructions.

1. Obtain the list and target ZIP in a new directory on an independent system.
2. Compare the retrieved list with the trusted SHA256SUMS saved before publication and verify the ZIP.
3. Extract to a fresh prefix and inspect internal SHA256SUMS and build identity.
4. Follow the [installation guide](INSTALL.md) for seven samples, diagnostics, a separate project and 17 numerical regression tests.

## Whole-tree checks

**Local packaging tools.** These tools neither push nor download.

1. For complete delivery freeze src/, prepare every target and run `python3 -B cmake/distribution/master.py inventory`.
2. Before configuring run `python3 -B cmake/distribution/master.py verify` and `python3 -B test/package/master_checks.py`.
3. Run the following separately on each [target](targets.txt).

```sh
CC=/usr/bin/clang python3 -B cmake/distribution/routes.py macos/arm64/appleclang ../apple-test --cmake-arg=-GNinja
```

Use the appropriate Windows development shell, --cmake-arg=-DCMAKE_C_COMPILER=cl and vcpkg for MSVC. For Universal quote `'--cmake-arg=-DCMAKE_OSX_ARCHITECTURES=arm64;x86_64'`. See [installation](MASTER.md).

### Preflight and receipt

Record master HEAD for delivery. Use BUILD.json to distinguish library and packaging commits.

```sh
python3 -B cmake/distribution/handoff.py prepare ../review
git -c core.autocrlf=false clone --no-local --single-branch --branch master . ../review/clone
CC=/usr/bin/clang python3 -B cmake/distribution/handoff.py receive ../review/receipt.json ../review/libis-master.zip ../review/clone macos/arm64/appleclang ../review/results --local --cmake-arg=-GNinja
```

Only after approval obtain [master](https://github.com/amath-doshisha/libis/tree/master) as ZIP and clone and follow the [README](../../README.md).

Retain receipt.json independently. The receipt identifies the distribution commit and every tracked file. Only after approval, obtain the hosted ZIP and a clean master clone, then run receive from a trusted checkout without --local. It compares the clone revision and origin, verifies both file trees against the retained record and exercises all three routes on each. The ZIP container itself can differ from a local git archive.

## Acceptance across all ten targets

Passing prepare and receive alone cannot establish installation on every target. For source-only testing use `python3 -B cmake/distribution/routes.py source ../source-test --cmake-arg=-GNinja`.

Use matching build hosts. Keep the independently recorded execution logs for cross builds. A Linux guest log named x86_64.log or aarch64.log must contain CPU followed by the guest architecture, and the following lines for each route I, II, III. Compute hashes on the guest. Write the markers only after checking both exit codes and the exact calculation output. The log itself is a test record, not proof of its origin.

```sh
echo "CPU $(uname -m)"
for route in I II III; do
  diag=$(sha256sum "diag-$route") || exit 1
  run=$(sha256sum "run-$route") || exit 1
  ./"diag-$route" || exit 1
  echo "DIAG $route ${diag%% *}"
  output=$(./"run-$route") || exit 1
  test "$output" = 'difference = 1' || exit 1
  echo "PASS $route ${run%% *} $output"
done
```

```sh
python3 -B cmake/distribution/summary.py ../results/*/routes.json --executions ../guest --output ../all-targets.json
```

Compare current lib/MASTER.json, lib/TESTS.json and [route checks](../../.github/workflows/master-routes.yml) with the selected targets.

Use a clean master tree with trusted history for upgrade and rollback.

```sh
CC=/usr/bin/clang GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)" python3 -B test/package/upgrade.py macos/arm64/appleclang c7ebeef1
```

## License verification

cmake/legal.sha256 covers 12 files including LICENSE, both editions of NOTICE and THIRD-PARTY, generated THIRD-PARTY.txt and six files under licenses/. Normalize CRLF to LF before hashing. Update only reviewed entries from their originals. CMake generates THIRD-PARTY.txt during configuration. Never regenerate the manifest from an installed tree or ZIP to resolve a mismatch.

CMake checks the files at configuration and before installation. Install in a clean location and reconfigure after changes. All 12 installed files must match the packaging revision. In BUILD.json, license_manifest_sha256 identifies the manifest and redistribution set to hold means external distribution is on hold. Rebuild from current sources if an old ZIP fails this check. Do not replace only the notices in an old binary package.

## GMP and MPFR replacement evidence

Check dependency_policy (LGPL-3.0) and dependency_details at the C BUILD.json root or for each MATLAB binary. Distinguish policy from recorded results.

- C scope linked_client describes the linked client.
- MEX scope mex records direct library references.
- Set replaceability_verified only after successful baseline, GMP, MPFR and combined replacement runs.

C dependency_replacement writes JSON named for the archive SHA-256. Run test/matlab/macos_replacement.py or test/matlab/native_replacement.py with `--reports <directory>`. Use fresh directories and keep reports with absolute paths private.

Pass trusted reports with `--reports <directory>` to pack.py, release.py build or matlab/tools/package.py. Match hashes and targets. Do not claim unverified tests for static archives or local MEX. Tests alone leave redistribution on hold. Review the source revision, target, ZIP, binary and license manifest separately for release C kits.

## Candidate dependency checks

For ordinary MEX packaging supply `--reports <work>/replacement-reports`. In candidate phase inspect ZIP contents, inventory, license texts, direct dependencies, runtime versions and replacement results. Keep trusted reports outside ZIPs. Old ZIPs remain unchanged and do not inherit new results.

For libis.a or libis.lib without embedded dependencies distinguish client linkage from archive inspection. Supply evidence for every recorded test. Do not transfer C results to MEX. Exclude evaluation builds. Passing these checks does not lift the hold.

Keep report.json with its kit and checksums. For partial coverage, PACKAGES.md and TESTS.json must describe the same targets. After candidate.py prepares the tree, collect routes.json from routes.py on each host for summary.py.

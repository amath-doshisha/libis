# Preparing and accepting a candidate

[日本語版](SELECTION.ja.md)

Use `candidate` for local evaluation and `release` for the isolated distribution. Both require a pinned commit, omission records and MATLAB source only (`"mex": {}, "stable": null`, no confirmation). Set Git author and committer names and email addresses in the environment before running final_audit.py for a release. The release label describes the files. The receipt stays on HOLD pending separate rights review and publication approval.

## Targets and availability

Distinguish supported targets from supplied ones. Match each selected C target to the same frozen source, common headers, compiler and acceptance records.

The development notice is replaced by the selected targets during assembly. A source-only candidate must omit the I and II rows and their commands. Check both languages. Defer rebuilding STALE archives until final release preparation.

## 1. Freeze source

Build and test a public checkout using the top-level README. The independent master omits development history. The source ID in the published selection records provenance and may be unavailable locally. For a derivative, commit a clean development tree, pin its full commit ID in a new plan and regenerate all kits, evidence and reviews. Exact reproduction requires the original private development repository, frozen inputs and build environment.

Work at the repository root. Check include against src and copy [selection.json](selection.json) outside the checkout. The development template uses HEAD for tests. The delivered file records the original pinned plan.

- Set c to actual [targets](targets.txt), e.g. `["macos/arm64/appleclang"]`.
- Development alone permits MEX variants by extension and API, e.g. `{"mexmaca64":["macos/arm64/appleclang/R2018a"]}`.
- Immediately before building check the official stable [MathWorks release](https://www.mathworks.com/products/new_products/latest_features.html) and record its update.

For omitted C targets, provide reason in English and optionally reason_ja in Japanese. Both guides use reason if reason_ja is absent. Use POST_PUBLICATION in the --deferred file for later hardware trials. They remain not_run. In the example below, set ALT_GMP and ALT_MPFR to absolute paths of compatible modified shared libraries.

### MATLAB source and exclusions

Verify MATLAB code in the candidate, ZIP and clone against matlab/runtime.sha256 and cmake/distribution/matlab-sources.sha256. The latter covers additional scripts, C sources, instructions and tools. Check both generated MATLAB guides separately. For reviewed sources record SHA-256 over LF-normalized content, two spaces and the repository-relative path. Exclude private test data.

Inspect names, content and nested C ZIP members. Reject executables, SDK files, runtime files, private material and MEX artifacts.

### Plan a source-only derivative from the public checkout

Start at the root of a fresh clone of this edition. Commit changes first. Keep both manifests and both test READMEs intact. Use a new external WORK directory, a new PLAN file and a separate unused OUT path outside the checkout. This route III example writes only a new PLAN. Skip step 2 and generate the candidate once at the start of step 3.

```sh
python3 -B - "$PLAN" <<'PYTHON'
import json, subprocess, sys
from pathlib import Path
targets = Path('cmake/distribution/targets.txt').read_text().splitlines()
reason = dict(status='excluded', tested=False, reason='Build from source using route III.',
              reason_ja='方式 III でソースからビルドします。')
plan = dict(phase='candidate', source=subprocess.check_output(
    ['git', 'rev-parse', 'HEAD'], text=True).strip(), c=[], mex={}, stable=None,
    omissions={t: reason for t in targets})
with open(sys.argv[1], 'x') as f:
    json.dump(plan, f)
PYTHON
```

## 2. Gather selected inputs

Build only selected C targets using the [static packaging guide](README.md).

```sh
rev=$(git rev-parse HEAD)
python3 -B cmake/distribution/release.py build "$WORK/c/macos/arm64" appleclang --revision "$rev" --target macos/arm64/appleclang --gmp 6.3.0 --mpfr 4.2.2 --cmake-arg=-GNinja --modified "$ALT_GMP" "$ALT_MPFR" --reports "$WORK/replacement-reports"
```

Keep C dependency_replacement evidence separate from MEX replacement reports.

Collect kit, report.json and SHA256SUMS per WORK/c/target. See [MEX build instructions](../../matlab/BUILD.md) for private development only.

### Static C review

Use `development` for local builds and `candidate` for evaluation. Before assembling a `release` with C kits, the maintainer must independently review the build reports, replacement evidence, license documents and exact inputs. Store the private JSON record in `WORK/static-review.json`. A source-only release needs no static review file.

Set `source` to the pinned 40-character commit ID. In `targets`, use each selected target as a key. Its value has three SHA-256 fields. Compute `binary` from the static library and `kit` from its original evaluation ZIP. For `license`, verify the packaged license documents against cmake/legal.sha256 and use the matching license_manifest_sha256 from BUILD.json. Set `scope` to `C static only`, `decision` to `reviewed` only after review, and `publication` to `HOLD`. Repeat the review if any input changes. Never reuse another revision’s record. Publication requires separate approval.

In a reviewed C ZIP, see BUILD.json → verification for status, samples, client, regression and dependency_replacement. Detailed build logs stay with the maintainer.

## 3. Compare contents and execution

### 3.1 Generate and audit the candidate

Use new paths for OUT and REPORT. Run the commands separately. Stop if generation fails. After a matching audit choose 3.2 for source only or 3.3 for supplied kits.

```sh
python3 -B cmake/distribution/candidate.py "$OUT" --plan "$PLAN" --work "$WORK"
python3 -B test/package/final_audit.py --candidate "$OUT" --plan "$PLAN" --work "$WORK"
```

Audit exit 2 means matching contents with HOLD. Exit 1 signals mismatch. Review generated instructions before testing.

### 3.2 Test a source-only candidate

Test route III on this host. Skip 3.3. Exit 2 can indicate outstanding environments. Check report.json as described in 3.5.

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT" --target source --cmake-arg=-GNinja
```

### 3.3 Test supplied static kits

Use only targets listed in the c field of PLAN.

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT" --target macos/arm64/appleclang --cmake-arg=-GNinja
```

On macOS arm64 pair appleclang with /usr/bin/clang, gcc with gcc-16, or llvm with the absolute path to LLVM clang. If direct compilation cannot find headers or libraries, specify both installation prefixes. This GCC example uses Homebrew. For other installations set each ROOT to the actual prefix. Universal 2 requires dedicated dependencies built for both CPUs.

```sh
GMP_ROOT=$(brew --prefix gmp)
MPFR_ROOT=$(brew --prefix mpfr)
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT-gcc" --target macos/arm64/gcc --cmake-arg=-GNinja "--cmake-arg=-DCMAKE_C_COMPILER=$(command -v gcc-16)" "--cmake-arg=-DGMP_ROOT=$GMP_ROOT" "--cmake-arg=-DMPFR_ROOT=$MPFR_ROOT"
```

On slow virtual machines, pass an option such as `--trial-timeout 7200` to `acceptance.py`. Each trial defaults to 1800 seconds and accepts 1 to 14400 seconds. A timeout never counts as a pass.

### 3.4 Test MATLAB source

Choose a separate output directory per environment. For the MATLAB source candidate omit --target. Set RELEASE to the confirmed stable release, CONFIRMATION to its evidence file, MATLAB to the executable and MATLAB_REPORT to a new output directory. This example targets Apple Silicon. Use --mex only for development kits with a dedicated ZIP.

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$MATLAB_REPORT" --build-confirmed "$RELEASE" --confirmation "$CONFIRMATION" --extension mexmaca64 --matlab "$MATLAB" --selected-only --cmake-arg=-GNinja
```

### 3.5 Merge reports and interpret exit codes

acceptance.py exits 0 for a complete pass, 1 for failure and 2 for incomplete coverage. For a named C target or a locally built MEX, --selected-only permits exit 0 when all selected ZIP and clone checks pass without other failures. Always retain report.json. Merge without this option and check technical and failed. Publication stays on HOLD.

For 3.2 omit --selected-only. In REPORT/report.json require passed for both C:source: and README:source: checks under zip and clone for the detected target. Confirm route III passed and failed is empty. Exit 2 alone does not prove those checks passed.

To aggregate, omit --target and repeat `--merge "$REPORT/report.json"` for each existing report, using a fresh output directory.

Run `python3 -B test/package/selection_matrix.py` during development.

## 4. Status, omissions and build records

- phase is development, candidate or release. These operations are local and perform no publishing or transmission.
- Key omissions by C target or extension, e.g. `{"mexw64":{"reason":"No test host","tested":false,"status":"untested"}}`. Candidate states are unbuilt, pending, hold, untested, failed or excluded. Use tested=true for failed and false for unbuilt or untested. Supply every reason for candidates. Partial API keys take the form mexmaca64/macos/arm64/appleclang/R2017b. Edit PLAN and regenerate to change reasons.
- With MEX record confirmation release, checked_at in UTC YYYY-MM-DDTHH:MM:SSZ, official URL and update (Initial or Update number). The operator verifies the release manually. Copy each acceptance.json to WORK/evidence/ preserving the layout below matlab/bin/. Check revision, class, gateway, compiler, time and providers in matlab/ACCEPTANCE.json.
- --mex tests a dedicated kit separately from direct use. After confirmation use a new --out with --confirmation, --build-confirmed, --extension and --matlab. For development MEX kits save the PLAN confirmation object separately. For source delivery pass a separate JSON file with the same four fields to --confirmation and omit confirmation from PLAN. Reuse a local source build after restart. C_complete alone does not establish full acceptance. Missing binaries alone do not preclude delivery.

## 5. Preview local changes

```sh
python3 -B cmake/distribution/compare.py "$OUT" --plan "$PLAN" --work "$WORK" --revision master
```

ADD, UPDATE and REMOVE describe the proposed changes only. Review every difference.

## 6. Handoff and acceptance

Register only the checked candidate in a dedicated distribution repository. Never publish development history.

Use a schema 1 receipt. Recreate older receipts using compare.py. With the delivery commit on local master test ZIP and clone separately, without remote access. Select source if no archive is supplied.

```sh
python3 -B cmake/distribution/handoff.py rehearse "$RECEIPT" macos/arm64/appleclang "$NEW_REPORT" --cmake-arg=-GNinja
```

### Reading acceptance results

`report.json` counts ZIP and clone separately. It covers C and README on ten targets and MATLAB source on four extensions. Unavailable C targets use route III (`source:target`).

- `supplied_tests` covers only supplied binaries and returns `not_applicable` when none are supplied. Route III failures count toward overall failure even before platform detection and are excluded from supplied binaries.
- `C_complete` requires all C and README trials including route III. `technical` includes MATLAB. Failures yield `failed`, otherwise outstanding trials yield `incomplete`.
- See `omissions` for supply decisions, `unexecuted` for outstanding trials, `failed` for failures and `post_publication` for deferred hardware tests.

When merging reports for the same candidate with `--merge`, optionally pass `--release-scope FILE`. The private JSON contains the report's `inventory` and three arrays partitioning every trial key exactly once: `required` (including all supplied binaries), `post_publication` and `blocked`. With a scope, `--deferred` accepts only matching classifications for unexecuted trials in the last two groups.

`release_scope_tests` grades required trials. The `release_scope_` prefix with `required`, `passed`, `failed` and `unexecuted` gives the counts. A merged report with incomplete overall coverage still exits with code 2 when required trials pass. Rights clearance and publication approval remain separate decisions.

Partial runs may leave trials unclassified. Before publication, match every key against the approved scope and verify the classification and a nonblank reason for each outstanding trial.

## 7. Acceptance of extracted candidates

Developers need Git. Inspect generated dependency instructions for each target.

acceptance.py builds a temporary local repository from the ZIP. Keep execution evidence distinct from file comparisons.

## Before handoff

Run `master.py check --files` on the candidate and confirm the independent receipt before adding files.

Verify the generated README against the selected C targets and check both MATLAB inventories. Keep the local build tools, tests and examples. Exclude prebuilt MEX files and vendor SDKs. Technical checks do not authorize publication.

## Private final rehearsal

Use a frozen candidate. LOCAL must be separate from the development tree.

    python3 -B cmake/distribution/final_audit.py "$OUT" "$WORK" "$LOCAL"
    python3 -B cmake/distribution/final_audit.py "$OUT" "$WORK" "$LOCAL" --verify

repository contains one isolated commit. Compare both the clone and ZIP with the approved candidate.

Optionally supply --deferred FILE for outstanding test keys, for example
`{"zip|MATLAB:source:mexa64":{"state":"BLOCKED","reason":"MATLAB unavailable"}}`.
Give each deferred key a reason when merging. Classification preserves the original `not_run` status and count.

|state|Reason|
|---|---|
|BLOCKED|A prerequisite such as hardware is unavailable|
|NOT_APPLICABLE|The trial does not apply|
|EXCLUDED|The trial is outside this verification plan|
|POST_PUBLICATION|Scheduled after publication, e.g. native Windows and Linux trials|

### Static kit build paths

release.py build remaps temporary paths during compilation. Check archives for local paths.

## Registering accepted C archives

1. Test a candidate from frozen source A and retain per-target results.
2. Run from the development checkout. Set WORK to the isolated acceptance directory.

```sh
python3 -B cmake/distribution/register_static.py --work WORK --add TARGET REPORT
python3 -B cmake/distribution/register_static.py
python3 -B cmake/distribution/master.py verify
```

3. Commit the archive under lib/TARGET together with lib/MASTER.json, lib/TESTS.json and lib/SHA256SUMS. Register in a local checkout outside synchronized folders. Keep the temporary directory outside them too. Registration replaces changed files individually and checks the result before removing .libis-static-previous. After interruption, stop concurrent writers and preserve both trees. If a backup exists, restore the full backup in an isolated checkout and run the two checks above. If only the lock remains, compare lib/ with the last verified commit. Remove the stale .libis-static-lock only after verifying recovery.
4. Rebuild and retest STALE targets after input changes. Documentation-only changes must preserve the compilation inputs.
5. For a delivery rehearsal after registration use the following command, matching PLAN source to the registered revision.

```sh
python3 -B cmake/distribution/candidate.py OUT --plan PLAN --work WORK --registered
```

When reviewing handoff.py output, compare DELIVERY.json and receipt.json with the selected contents. Check lib/README.md and matlab/README.md against the delivered routes. Trace MATLAB inputs through matlab-inputs.txt and distinguish kit creation by pack.py from MATLAB packaging by package.py.

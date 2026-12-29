# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Summarize trusted local replacement trials without shipping host paths."""
from hashlib import sha256
import json
from pathlib import Path
import re

KEYS = ("gmp", "mpfr")
CASES = ([], ["gmp"], ["mpfr"], ["gmp", "mpfr"])


def policy():
    return dict(license="LGPL-3.0", bundled=False, linkage="dynamic")


def require(ok):
    if not ok:
        raise ValueError("Inconsistent GMP/MPFR replacement evidence")


def fingerprint(value):
    require(isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value))
    return value


def trial_record(paths, versions, result, selected):
    return dict(replaced=[KEYS[i] for i in selected], numerical=[result],
                providers={key: dict(sha256=sha256(path.read_bytes()).hexdigest(),
                                     version=version, link="direct")
                           for key, path, version in zip(KEYS, paths, versions)})


def mex_report(directory, identity, runs):
    if directory is None:
        return
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / (fingerprint(identity) + ".json")
    if not runs:
        path.write_text('{"status":"incomplete"}\n', encoding="utf-8")
        return
    report = dict(status="passed", replacement_tested=True, mex=dict(sha256=identity),
                  modified_inputs=[runs[i+1]["providers"][key] for i,key in enumerate(KEYS)],
                  runs=runs)
    path.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")


def summarize(raw, identity, mex):
    report = json.loads(raw)
    require(report["status"] == "passed" and report["replacement_tested"] is True)
    require(report["mex" if mex else "libis"]["sha256"] == identity)
    runs = report["runs"]
    require([run["replaced"] for run in runs] == list(CASES))
    values = runs[0]["numerical"]
    require(isinstance(values, list) and len(values) == (1 if mex else 36))
    if mex:
        require(values[0].startswith("RESULT ") and float(values[0][7:]) == 2**0.5)
    else:
        require(all(len(s.split("\t")) == 4 and s.split("\t")[2] == "PASS" for s in values))
        require(len({tuple(s.split("\t")[:2]) for s in values}) == 36)
    require(len(report["modified_inputs"]) == 2)
    providers = {}
    for i, key in enumerate(KEYS):
        original = runs[0]["providers"][key]
        normal = fingerprint(original["sha256"])
        changed = fingerprint(report["modified_inputs"][i]["sha256"])
        require(normal != changed)
        alternate = runs[i+1]["providers"][key]["version"]
        require(isinstance(alternate, str) and re.fullmatch(r"[0-9]+[.][0-9]+[.][0-9]+", alternate))
        for run in runs:
            item = run["providers"][key]
            require(run["numerical"] == values)
            require(item["sha256"] == (changed if key in run["replaced"] else normal))
            require(item["link"] == original["link"])
            require(item["version"] == (alternate if key in run["replaced"] else original["version"]))
        providers[key] = dict(original_sha256=normal, modified_sha256=changed,
                              runtime_version=original["version"], link=original["link"])
    return dict(artifact_sha256=identity, report_sha256=sha256(raw).hexdigest(),
                tested_sha256=identity if mex else fingerprint(report["executable"]["sha256"]),
                providers=providers)


def metadata(row, reports=None, *, audit=False):
    """The policy is a requirement. Observations belong to one binary only."""
    try:
        return _details(row, reports, audit)
    except (TypeError, KeyError, IndexError, AttributeError) as exc:
        raise ValueError("Malformed dependency record") from exc


def _details(row, reports, audit):
    mex = "direct_dependencies" in row
    identity = fingerprint(row["sha256"])
    evidence = None
    if audit:
        require(isinstance(row.get("dependency_details"), dict))
        evidence = row["dependency_details"].get("evidence")
    elif reports is not None:
        path = Path(reports)/(identity+".json")
        if path.exists():
            try:
                evidence = summarize(path.read_bytes(), identity, mex)
            except (TypeError, KeyError, IndexError, AttributeError) as exc:
                raise ValueError(f"Malformed replacement report: {path}") from exc
    details = dict(scope="mex" if mex else "linked_client", evidence=evidence)
    if evidence is not None:
        require(set(evidence) == {"artifact_sha256", "report_sha256", "tested_sha256", "providers"})
        require(set(evidence["providers"]) == set(KEYS))
        require(evidence["artifact_sha256"] == identity)
        fingerprint(evidence["report_sha256"])
        tested = fingerprint(evidence["tested_sha256"])
        require(not mex or tested == identity)
    if mex:
        links = row["direct_dependencies"]
        require(isinstance(links, dict) and set(links) == set(KEYS))
        require(all(isinstance(items, list) and all(isinstance(n, str) and n for n in items)
                    for items in links.values()))
    for key in KEYS:
        version = row[key.upper()]
        require(isinstance(version, str) and re.fullmatch(r"\d+\.\d+\.\d+", version))
        direct = mex and bool(row["direct_dependencies"][key])
        if evidence is not None:
            provider = evidence["providers"][key]
            require(set(provider) == {"original_sha256", "modified_sha256", "runtime_version", "link"})
            require(fingerprint(provider["original_sha256"]) != fingerprint(provider["modified_sha256"]))
            require(provider["link"] in ("direct", "indirect"))
            require(re.fullmatch(r"\d+\.\d+\.\d+", provider["runtime_version"]))
            if mex:
                require(direct and provider["link"] == "direct")
            else:
                require(provider["runtime_version"] == version)
        details[key.upper()] = dict(version=version, replaceability_verified=evidence is not None,
            linkage=("external" if not mex else "dynamic" if direct else "unknown"))
    if audit:
        require(details == row["dependency_details"])
        for key in KEYS:
            require(row["dependency_details"][key.upper()]["replaceability_verified"] is (evidence is not None))
    return details


def candidate_record(row, reports, *, mex):
    """Compare the declared result with independent, trusted trial files."""
    if any(row.get(k, False) is not False for k in
           ("preview", "local_only", "test_only", "legacy_cpl_notice")):
        raise ValueError("Evaluation-only binary in candidate")
    if row.get("bundled_dependencies", []) != []:
        raise ValueError("Bundled dependencies in candidate")
    if ("direct_dependencies" in row) != mex:
        raise ValueError("Wrong dependency record type")
    details = metadata(row, audit=True)
    # Static libis has no runtime of its own. Never promote a client's result to a MEX.
    if not mex and details["evidence"] is None:
        return
    if details["evidence"] is None or metadata(row, reports) != details:
        raise ValueError("Missing or mismatched replacement report for " + row["sha256"])
    for key in KEYS:
        provider = details["evidence"]["providers"][key]
        if provider["runtime_version"] != row[key.upper()]:
            raise ValueError("Header/runtime version mismatch: " + key)

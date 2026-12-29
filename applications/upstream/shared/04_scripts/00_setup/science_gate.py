"""Evidence-based scientific gates; computation completion never marks a gate PASS."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import re
import sys
import uuid

ROOT = Path(__file__).resolve().parents[2]
from provenance import digest, git_state, utc_now

ACCEPTED = {"PASS", "PASS_WITH_WARNINGS"}
STATES = {"NOT_STARTED", "IN_PROGRESS", "PASS", "PASS_WITH_WARNINGS", "BLOCKED"}
DEPENDENCIES = {"H0": [], "H1": ["H0"], "H2": ["H1"], "H3": ["H2"],
                "H4": ["H3"], "H5": ["H4"], "H6": ["H5"], "H7": ["H6"],
                "H8": ["H4"], "H9": ["H8"], "H10": ["H9"]}


def review_hash(record):
    return hashlib.sha256(json.dumps(record, sort_keys=True).encode("utf-8")).hexdigest()


def paths(root, dataset):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,119}", dataset):
        raise ValueError("Invalid dataset")
    base = root / "02_metadata/harmonized" / dataset
    return base / "DATASET_MANIFEST.yaml", base / "STAGE_GATES.json"


def check(root, dataset, gate, acknowledge_warnings=False, starting=True, cross_study=True):
    manifest_path, state_path = paths(root, dataset)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    state = json.loads(state_path.read_text(encoding="utf-8"))
    if gate not in DEPENDENCIES:
        raise ValueError("Unknown scientific gate")
    if manifest.get("dataset") != dataset or state.get("dataset") != dataset:
        raise ValueError("Dataset identity mismatch")
    if manifest.get("scientific_scope") == "outside_rnaseq" and gate != "H0":
        raise ValueError("Dataset outside the main RNA-seq scope")
    if starting and state["gates"][gate]["status"] == "BLOCKED":
        raise ValueError(f"{gate} explicitly BLOCKED; resolve and document before starting")
    visited, warnings = {}, []
    def inspect(stage):
        for dependency in DEPENDENCIES[stage]:
            if dependency in visited:
                continue
            record = state["gates"][dependency]
            if record["status"] not in ACCEPTED:
                raise ValueError(f"{gate} blocked: prerequisite {dependency}={record['status']}")
            if not record.get("evidence"):
                raise ValueError(f"{dependency} has no review evidence")
            if dependency != "H0" and record.get("manifest_sha256") != digest(manifest_path):
                raise ValueError(f"{dependency} review predates a change to the dataset manifest")
            for prior in DEPENDENCIES[dependency]:
                if record.get("prerequisite_review_hashes", {}).get(prior) != review_hash(state["gates"][prior]):
                    raise ValueError(f"{dependency} review predates a change to prerequisite {prior}")
            for evidence in record["evidence"]:
                evidence_path = (root / evidence["path"]).resolve()
                if root.resolve() not in evidence_path.parents or digest(evidence_path) != evidence["sha256"]:
                    raise ValueError(f"{dependency} evidence missing or changed")
            if record["status"] == "PASS_WITH_WARNINGS":
                warnings.append(dependency)
            visited[dependency] = record["status"]
            inspect(dependency)
    inspect(gate)
    if warnings and not acknowledge_warnings:
        raise ValueError(f"Acknowledge reviewed warnings explicitly: {', '.join(warnings)}")
    eligibility = None
    if gate in ("H5", "H6", "H7", "H8", "H9", "H10"):
        with (root / "00_admin/DATASET_SCIENTIFIC_STATUS.csv").open(encoding="utf-8-sig", newline="") as inp:
            decisions = {r["dataset"]: r for r in csv.DictReader(inp)}
        field = "heterogeneity_use" if gate in ("H5", "H6", "H7") else "pathways_use" if gate == "H8" else "meta_analysis_use"
        decision = decisions[dataset]
        if decision[field] not in ("ELIGIBLE", "ELIGIBLE_WITH_WARNINGS") or not decision["evidence"]:
            raise ValueError(f"Scientific eligibility for {field} has not been reviewed with evidence")
        if decision[field] == "ELIGIBLE_WITH_WARNINGS" and not acknowledge_warnings:
            raise ValueError("Scientific eligibility warnings need explicit acknowledgement")
        evidence = []
        for relative in decision["evidence"].split(";"):
            evidence_path = (root / relative.strip()).resolve()
            if root.resolve() not in evidence_path.parents or not evidence_path.is_file():
                raise ValueError("Scientific eligibility evidence is missing or outside the project")
            evidence.append({"path": evidence_path.relative_to(root).as_posix(), "sha256": digest(evidence_path)})
        eligibility = {"field": field, "decision": decision[field], "evidence": evidence,
                       "registry_sha256": digest(root / "00_admin/DATASET_SCIENTIFIC_STATUS.csv")}
    if cross_study and gate in ("H9", "H10"):
        plan = json.loads((root / "05_analysis/cross_dataset/COHORT_PLAN.json").read_text(encoding="utf-8"))
        selected = plan["datasets"]
        if plan["status"] != "FROZEN" or len(set(selected)) < 2 or dataset not in selected or not plan.get("independence_resolved"):
            raise ValueError("Cross-study plan must be frozen with compatible cohorts and resolved dependencies")
        for other in selected:
            if other != dataset:
                check(root, other, "H9", acknowledge_warnings, starting=False, cross_study=False)
    return {"gate": gate, "manifest_sha256": digest(manifest_path),
            "stage_gates_sha256": digest(state_path), "prerequisites": visited,
            "warnings_acknowledged": warnings, "scientific_eligibility": eligibility}


def set_gate(args):
    _, path = paths(ROOT, args.dataset)
    lock = path.with_name(".GATE_REVIEW_LOCK")
    with lock.open("x", encoding="utf-8") as stream:
        stream.write(f"{platform.node()} {utc_now()}\n")
    try:
        _set_gate_locked(args)
    finally:
        lock.unlink()


def _set_gate_locked(args):
    if not args.note.strip() or not args.reviewer.strip():
        raise ValueError("Review note and reviewer cannot be empty")
    manifest, path = paths(ROOT, args.dataset)
    state = json.loads(path.read_text(encoding="utf-8"))
    if args.state in ACCEPTED or args.state == "IN_PROGRESS":
        check(ROOT, args.dataset, args.gate, args.acknowledge_warnings, starting=False)
    if args.state in ACCEPTED and not args.evidence:
        raise ValueError("PASS requires evidence, never just a completed run")
    if args.state == "PASS_WITH_WARNINGS" and not args.warnings:
        raise ValueError("PASS_WITH_WARNINGS needs explicit warnings")
    evidence = []
    for relative in args.evidence:
        source = (ROOT / relative).resolve()
        if ROOT.resolve() not in source.parents or not source.is_file():
            raise ValueError("Evidence must be a project file")
        # Do not trigger global data hydration to approve a gate.
        if source.relative_to(ROOT).parts[:2] in (("03_data", "processed_original"), ("03_data", "raw")):
            raise ValueError("Use an audit/report as evidence, not the raw data file itself")
        evidence.append({"path": source.relative_to(ROOT).as_posix(), "sha256": digest(source)})
    record = {"status": args.state, "note": args.note, "warnings": args.warnings,
              "reviewer": args.reviewer, "reviewed_utc": utc_now(), "host": platform.node(),
              "evidence": evidence, "manifest_sha256": digest(manifest), "git": git_state(ROOT)}
    record["prerequisite_review_hashes"] = {g: review_hash(state["gates"][g]) for g in DEPENDENCIES[args.gate]}
    history = state.setdefault("history", [])
    history.append({"gate": args.gate, "previous": state["gates"][args.gate], "new": record})
    state["gates"][args.gate] = record
    temporary = path.with_name(path.name + f".{uuid.uuid4().hex}.tmp")
    temporary.write_text(json.dumps(state, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)
    print(f"Recorded {args.dataset} {args.gate}={args.state}; downstream prerequisites are rechecked on every run")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    for name in ("check", "status", "set"):
        child = subs.add_parser(name)
        child.add_argument("--dataset", required=True)
        if name != "status":
            child.add_argument("--gate", choices=DEPENDENCIES, required=True)
            child.add_argument("--acknowledge-warnings", action="store_true")
        if name == "set":
            child.add_argument("--state", choices=sorted(STATES), required=True)
            child.add_argument("--note", required=True)
            child.add_argument("--reviewer", required=True)
            child.add_argument("--evidence", action="append", default=[])
            child.add_argument("--warnings", action="append", default=[])
    args = parser.parse_args()
    try:
        if args.command == "set":
            set_gate(args)
        elif args.command == "check":
            print(json.dumps(check(ROOT, args.dataset, args.gate, args.acknowledge_warnings), indent=2))
        else:
            print(paths(ROOT, args.dataset)[1].read_text(encoding="utf-8"))
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(1, f"{type(exc).__name__}: {exc}\n")


if __name__ == "__main__":
    main()

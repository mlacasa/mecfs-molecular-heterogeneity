"""Extract the aggregate rows cited in Results from checksum-verified archived outputs."""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def saved_rows(project, resource, filename, fields):
    with (ROOT / "docs" / "source_outputs.csv").open(encoding="utf-8-sig", newline="") as source:
        matches = [row for row in csv.DictReader(source)
                   if row["Clave"] == resource and Path(row["Archivo"]).name == filename]
    if len(matches) != 1:
        raise ValueError(f"Expected one registered source for {resource}/{filename}")
    record = matches[0]
    content = (project / record["Archivo"]).read_bytes()
    if hashlib.sha256(content).hexdigest() != record["SHA256"]:
        raise ValueError(f"Checksum mismatch for {record['Archivo']}")
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(content)), encoding="utf-8", newline="") as stream:
        return [{key: row[key] for key in fields} for row in csv.DictReader(stream)]


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, type=Path, help="Archive root containing 06_results/runs")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "aggregates")
    args = parser.parse_args()
    field_names = ["context", "system", "group", "n", "ratio", "ratio_omit"]
    rows = saved_rows(args.project, "V", "influence_both_groups.csv.gz", field_names)
    combined = [row for row in rows if row["context"] == "B" and row["system"] == "ALL"]
    if len(combined) != 2 or {r["group"] for r in combined} != {"P", "C"}:
        raise ValueError("Expected one combined baseline B-cell row per group")
    control = next(r for r in combined if r["group"] == "C")
    patient = next(r for r in combined if r["group"] == "P")
    if control["ratio"] != patient["ratio"]:
        raise ValueError("Primary estimates disagree between deletion groups")
    omission = [{"context": "B", "representation": "block80 (all domains)", "visit": "baseline",
                 "omitted_group": "C", "patients": int(patient["n"]), "controls_full": int(control["n"]),
                 "controls_after_omission": int(control["n"]) - 1, "ratio_full": control["ratio"],
                 "ratio_after_omission": control["ratio_omit"]}]
    field_names = ["group", "visit", "a", "system_a", "b", "system_b", "n", "rho"]
    rows = saved_rows(args.project, "B", "cross_systems.csv.gz", field_names)
    matched = [row for row in rows if row["a"] == "QC957" and row["b"] == "Quest"
               and row["system_a"] == "system/Cofactors and Vitamins"
               and row["system_b"] == "system/Inflammation"
               and row["visit"] in {"baseline_radius", "followup_radius"}]
    expected = {(g, v) for g in ("P", "C") for v in ("baseline_radius", "followup_radius")}
    if len(matched) != 4 or {(r["group"], r["visit"]) for r in matched} != expected:
        raise ValueError("Expected two groups at each of two matched visits")
    for group in ("P", "C"):
        if len({r["n"] for r in matched if r["group"] == group}) != 1:
            raise ValueError(f"Different matched donor counts across visits in group {group}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.output_dir / "B_combined_control_omission.csv", omission)
    write_rows(args.output_dir / "cofactor_inflammation_visits.csv", sorted(matched, key=lambda r: (r["group"] != "P", r["visit"])))


if __name__ == "__main__":
    main()

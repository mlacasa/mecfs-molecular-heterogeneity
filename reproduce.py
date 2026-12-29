"""Rebuild the figure set and verify aggregate tables in an isolated work directory."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
COMP = "D138_Analysis_Companion.zip"
AUDIT = "D138_Robustness_Reproducibility.zip"
DIGESTS = {
    COMP: "4e52d509a3118c628280bacacb88792dc835869e247178c2f66dd92d763354ec",
    AUDIT: "6fef7160d0a2bcb4c986daaaa12cbfa365300158d9af3557d9b5d9e1c93d0af8",
}


RELEASE_DIGESTS = {
    COMP: "94087166536af1d103a4121feef24828ef751ddf5f30738d748db80259460cac",
    AUDIT: "c6f4ff0b50541048e411b78567b88dabc1af709215c85c04cb304448fcea9a69",
}


def stage(archive, dest, prefixes):
    """Read only fixed-version numerical inputs. Never execute archive scripts."""
    with archive.open('rb') as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() not in (DIGESTS[archive.name], RELEASE_DIGESTS[archive.name]):
            raise ValueError(f"Unexpected revision of {archive.name}. Use the original unmodified ZIP.")
        with zipfile.ZipFile(stream) as z:
            for name in z.namelist():
                if name.startswith(prefixes) and name.endswith(('.csv', '.json', '.npz', '.csv.gz', '.xlsx')):
                    target = (dest / name).resolve()
                    if not target.is_relative_to(dest):
                        raise ValueError(name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(z.read(name))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, help="Local directory with both original ZIPs")
    parser.add_argument("output", type=Path, help="New directory outside the checkout")
    parser.add_argument("--excel-python", default=sys.executable, help="Optional separate interpreter with openpyxl")
    parser.add_argument("--tables-only", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() or out.is_relative_to(ROOT):
        parser.error("Choose a new directory outside the checkout.")
    inputs = args.archives.resolve()
    for name in DIGESTS:
        if not (inputs / name).is_file():
            parser.error(f"Missing {inputs / name}. For a data-free run use python -m examples.synthetic.")
    with tempfile.TemporaryDirectory(prefix="mecfs_") as folder:
        tmp = Path(folder).resolve()
        base = tmp / "baseline"
        rob = tmp / "robustness"
        stage(inputs / COMP, tmp, ("baseline/aggregates/", "baseline/config/", "baseline/workbook/",
                                   "baseline/docs/quantitative_claims.csv", "baseline/outputs/tables/", "v013/data/"))
        stage(inputs / AUDIT, rob, tuple(k + "/tables/" for k in
              ("A1_A2_BioMapAI", "A2_Gardella", "A3_BioMapAI", "A4_A5_Gardella")))
        for src, dst in (("scripts", base/"scripts"), ("geometry", base/"geometry"),
                         ("robustness", rob), ("workbooks", tmp)):
            for f in (ROOT / src).rglob("*.py"):
                target = dst / f.relative_to(ROOT / src)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(f, target)
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg",
                   MPLCONFIGDIR=str(tmp / "cache"), D138_BASELINE_AGGREGATES=str(base / "aggregates"),
                   D138_A2_GARDELLA=str(rob / "A2_Gardella"))
        env.pop("PYTHONPATH", None)
        def run(cwd, *cmd, python=sys.executable):
            subprocess.run([python, "-B", *map(str, cmd)], check=True, env=env, cwd=cwd)
        result = tmp / "result"
        table = result / "tables"
        table.mkdir(parents=True)
        tables = base / "outputs/tables"
        reference = {p.name: p.read_bytes() for p in tables.glob("*.csv")}
        for name in reference:
            (tables / name).unlink()
        for script in ("tables", "derive_block_tables", "check_article"):
            run(base, "scripts/" + script + ".py")
        if len(reference) != 6:
            raise ValueError("Expected six archived tables.")
        for name, content in reference.items():
            f = tables / name
            if f.read_bytes().replace(b"\r\n", b"\n") != content.replace(b"\r\n", b"\n"):
                raise ValueError(f"Mismatch in {name}")
            shutil.copyfile(f, table / name)
        run(tmp, "v014/build_supplementary_workbook.py", "--audit", inputs / AUDIT,
            "--out", result / "workbook", python=args.excel_python)
        if not args.tables_only:
            figs = result / "figures"
            run(tmp, ROOT / "scripts/render_figures.py", "--companion", tmp, "--out", figs)
            bio, adj, cf = (rob / k for k in ("A1_A2_BioMapAI", "A3_BioMapAI", "A4_A5_Gardella"))
            for d in (adj / "figures", adj / "logs", cf / "figures"):
                d.mkdir(exist_ok=True)
            run(bio, "bio_combined.py")
            run(adj, "scripts/figure.py")
            run(cf, "scripts/combined_A4.py", "tables", bio / "tables/A4_simultaneous_metabolic.csv", "figures")
            run(cf / "scripts", "-c", "import gardella_figures as g; g.run('../tables')")
            for i, f in enumerate((bio/"figures/A1_chemical_representations.pdf", bio/"figures/A2_donor_bootstrap.pdf",
                                   adj/"figures/Figure_A3.pdf", cf/"figures/A4_selection_calibration.pdf",
                                   cf/"tables/A5_Gardella.pdf"), start=3):
                shutil.copyfile(f, figs / f"SFig{i}_{f.name}")
            if len(list(figs.glob("*.pdf"))) != 15:
                raise RuntimeError("Figure count mismatch")
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(result, out)
        print("Verified aggregate tables. Results written to", out)


if __name__ == "__main__":
    main()

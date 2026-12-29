"""Generate all 18 figure PDFs using only the bundled source and aggregate inputs."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
MAIN = [
    "FigM_framework", "Fig1_systems", "Fig2_attribution", "Fig3_persistence",
    "Fig4_modalities", "Fig5_physiology", "Fig6_biochemistry",
    "SFig1_peak_radius", "SFig2_direction_screen", "SFig8_geometry", "Graphical_Abstract",
]
NAMES = ["Figure_" + str(i) for i in range(1, 7)] + ["Figure_S9", "Figure_S1", "Figure_S2", "Figure_S8", "Graphical_Abstract"]


def validate():
    lines = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in lines:
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file():
            raise FileNotFoundError(name)
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Unexpected file contents: {name}")
    print(f"Verified {len(lines)} files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("figures"), help="New output directory")
    parser.add_argument("--check-only", action="store_true", help="Check archive integrity and exit")
    args = parser.parse_args()
    validate()
    if args.check_only:
        return
    out = args.out.resolve()
    if out.exists():
        parser.error("Choose a new directory with --out. Existing output is preserved.")
    if any(out.is_relative_to(ROOT / n) for n in ("scripts", "inputs", "robustness")):
        parser.error("Choose a destination outside the source and input folders.")
    with tempfile.TemporaryDirectory(prefix="mecfs_fig_") as folder:
        tmp = Path(folder).resolve()
        inputs = ROOT / "inputs"
        rob = tmp / "robustness"
        shutil.copytree(ROOT / "robustness", rob, ignore=shutil.ignore_patterns("__pycache__"))
        for files in inputs.glob("*/tables"):
            shutil.copytree(files, rob/files.parent.name/"tables")
        bio = rob / "A1_A2_BioMapAI"
        adj = rob / "A3_BioMapAI"
        cf = rob / "A4_A5_Gardella"
        for d in (adj/"figures", adj/"logs", cf/"figures"):
            d.mkdir(exist_ok=True)
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg",
                   MPLCONFIGDIR=str(tmp / "cache"), PYTHONUTF8="1",
                   D138_BASELINE_AGGREGATES=str(inputs / "baseline/aggregates"),
                   D138_A2_GARDELLA=str(rob / "A2_Gardella"))
        env.pop("PYTHONPATH", None)
        def run(cwd, *cmd):
            subprocess.run([sys.executable, "-B", *map(str, cmd)], check=True, env=env, cwd=cwd)
        print("Rendering original panels for the revised set...", flush=True)
        run(tmp, ROOT / "scripts/render_figures.py", "--companion", inputs, "--out", tmp/"main")
        print("Rendering Figures S3–S7...", flush=True)
        run(bio, "bio_combined.py")
        run(adj, "scripts/figure.py")
        run(cf, "scripts/combined_A4.py", "tables", bio / "tables/A4_simultaneous_metabolic.csv", "figures")
        run(cf / "scripts", "-c", "import gardella_figures as g; g.run('../tables')")
        results = {name: tmp/"main"/(stem + ".pdf") for name, stem in zip(NAMES, MAIN)}
        results.update({
            "Figure_S3": bio/"figures/A1_chemical_representations.pdf",
            "Figure_S4": bio/"figures/A2_donor_bootstrap.pdf",
            "Figure_S5": adj/"figures/Figure_A3.pdf",
            "Figure_S6": cf/"figures/A4_selection_calibration.pdf",
            "Figure_S7": cf/"tables/A5_Gardella.pdf",
        })
        run(tmp, ROOT / "extension/plates.py", tmp/"new")
        for orig, target in [("Figure_6","Figure_S10"),("Figure_4","Figure_S11"),("Figure_5","Figure_S12")]:
            results[target]=results.pop(orig)
        for k in ["Figure_1","Figure_4","Figure_5","Graphical_Abstract"]:
            results[k]=tmp/"new"/(k+".pdf")
        if len(results) != 18:
            raise RuntimeError("Figure count mismatch")
        for path in results.values():
            with path.open("rb") as stream:
                if stream.read(5) != b"%PDF-":
                    raise ValueError(f"Invalid PDF: {path.name}")
        out.mkdir(parents=True, exist_ok=False)
        for label, src in results.items():
            shutil.copyfile(src, out / (label + ".pdf"))
        print(f"Created 18 PDFs in {out}")


if __name__ == "__main__":
    main()

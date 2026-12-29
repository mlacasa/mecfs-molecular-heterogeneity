"""Render the seven main figures, graphical abstract and Figures S1 and S2 from external aggregates."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--companion", type=Path, required=True, help="Extracted Analysis Companion containing baseline/ and v013/")
    parser.add_argument("--out", type=Path, required=True, help="New or empty destination outside the code checkout")
    args = parser.parse_args()
    source = Path(__file__).resolve().parent
    companion = args.companion.resolve()
    target = args.out.resolve()
    if target.is_relative_to(source.parent):
        parser.error("Choose an output directory outside this code checkout.")
    if target.exists() and any(target.iterdir()):
        parser.error("The output directory must be new or empty.")
    target.mkdir(parents=True, exist_ok=True)
    data = companion / "baseline" / "aggregates"
    figure_data = companion / "v013" / "data"
    inputs = ("source_T2_dispersion", "metabolites_projected", "persistence", "seguimiento_celular",
              "todas_modalidades", "oxygen_by_radius", "oxygen_current_bins", "peak_axes",
              "peak_distances", "pc1_associations", "pc1_peak_bands", "pc1_loadings", "axis_loadings")
    with tempfile.TemporaryDirectory(prefix="d138_figures_") as folder:
        root = Path(folder)
        scripts = root / "scripts"
        scripts.mkdir()
        tables = root / "aggregates"
        tables.mkdir()
        figures = root / "outputs" / "figures"
        figures.mkdir(parents=True)
        for name in inputs:
            shutil.copyfile(data / (name + ".csv"), tables / (name + ".csv"))
        modules = ("chemical_figure", "persistence_figure", "figuras", "screen", "schematics", "results_figure_6")
        for name in modules:
            shutil.copyfile(source / (name + ".py"), scripts / (name + ".py"))
        env = dict(os.environ, MPLCONFIGDIR=str(root / "matplotlib"), PYTHONDONTWRITEBYTECODE="1")
        def run(*command):
            subprocess.run([sys.executable, "-B", *map(str, command)], cwd=scripts, env=env, check=True)
        run(source / "figure1_methodological_framework.py", "--out", figures)
        run(source / "render_systems_v014.py", "--data", figure_data, "--out", figures)
        run(scripts / "chemical_figure.py")
        run("-c", "import persistence_figure, figuras, screen; persistence_figure.repeat_visits(); figuras.modalities(); figuras.oxygen(); screen.oxygen(); import schematics")
        run(scripts / "results_figure_6.py")
        run(source / "render_graphical_abstract.py", "--data", figure_data, "--out", figures)
        stems = ["FigM_framework", "Fig1_systems", "Fig2_attribution", "Fig3_persistence", "Fig4_modalities",
                 "Fig5_physiology", "Fig6_biochemistry", "SFig1_peak_radius", "SFig2_direction_screen", "SFig8_geometry", "Graphical_Abstract"]
        for stem in stems:
            pdf = figures / (stem + ".pdf")
            if not pdf.is_file():
                raise FileNotFoundError(pdf)
            shutil.copyfile(pdf, target / pdf.name)


if __name__ == "__main__":
    main()

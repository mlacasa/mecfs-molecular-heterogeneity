"""Draw the D138 Methods figure. Requires Python >=3.9 and Matplotlib >=3.8.
Run: python figure1_methodological_framework.py --out .
The diagram uses published design counts, not individual measurements.
"""
import argparse
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch, FancyBboxPatch, Rectangle

WIDTH, HEIGHT = 183, 242  # mm at the intended two-column size
NAME = "FigM_framework"
INK = "#192F3D"
MUTED = "#3C515C"
GRAY = "#51616C"
BLUE = "#236683"
TEAL = "#116A65"
OCHRE = "#85501F"
STAGES = (
    (GRAY, "Standard bioinformatics"),
    (BLUE, "Biological blocks"),
    (TEAL, "Integrated geometry"),
    (OCHRE, "Analytical outputs"),
)


def draw(out):
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1795996800")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none", "svg.hashsalt": "D138-methods-v1",
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white",
        "axes.unicode_minus": True,
    })
    fig = plt.figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4), facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.axis("off")
    checks = []

    def label(x, y, txt, fs=7.55, color=INK, bold=False, max_width=None, ha="left"):
        obj = ax.text(x, y, txt, fontsize=fs, color=color,
                      fontweight="bold" if bold else "normal",
                      va="center", ha=ha, linespacing=1.17)
        if max_width is not None:
            checks.append((obj, max_width))
        return obj

    def panel(x, y, w, h, fc, ec, r=1.25):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                    facecolor=fc, edgecolor=ec, linewidth=.56))

    def line(x0, y0, x1, y1, color, lw=.7):
        ax.plot([x0, x1], [y0, y1], color=color, linewidth=lw,
                solid_capstyle="round", clip_on=False)

    def arrow(x0, y0, x1, y1, color, size=5.4):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                     mutation_scale=size, color=color, linewidth=.75,
                                     shrinkA=0, shrinkB=0))

    def heading(letter, title, y, colour, note=""):
        panel(3, y-2.4, 5.1, 4.8, colour, colour, .8)
        label(5.55, y, letter, 8.1, "white", True, ha="center")
        label(10, y, title, 10.6, INK, True)
        if note:
            label(179.8, y+.12, note, 6.95, MUTED, ha="right")

    # B displays one vector per baseline donor (Gardella) or donor and visit (Vu, BioMapAI).
    xcols = (3, 63, 123)
    width = 57
    centre = tuple(x + width / 2 for x in xcols)

    label(3, 5.0, "Cohort-specific processing and a common geometric framework",
          12.5, INK, True, 177)
    label(3, 10.4, "for molecular heterogeneity analysis", 12.5, INK, True)
    for x, (col, legend) in zip((3, 52, 94, 140), STAGES):
        ax.add_patch(Rectangle((x, 15.8), 2.15, 2.15, color=col, linewidth=0))
        label(x+3.6, 16.88, legend, 7.25, MUTED)

    heading("A", "Cohort-specific inputs and processing", 24.5, GRAY)
    branches = [
        ("Gardella", "GSE293840",
         ("Baseline plasma cfRNA", "93 ME/CFS · 75 controls"),
         [("Gene-level counts", "Filter to 17,432 eligible genes"),
          ("TMM normalisation", "Transform to log₂ CPM"),
          ("ssGSEA · MSigDB Hallmark sets", "48 eligible pathway scores")],
         ("First-test VO₂peak available for", "63 patients and 56 controls.")),
        ("Vu", "GSE214283",
         ("Single-cell RNA-seq", "30 ME/CFS · 28 controls"),
         [("B, CD4 T, CD8 T, monocyte and NK", "cell populations analysed separately"),
          ("Sum UMIs by donor × visit", "Filter pseudobulk genes within type"),
          ("TMM, log₂ CPM and ssGSEA", "43–47 Hallmark scores per type")],
         ("Paired sampling at baseline and", "24 h after exercise.")),
        ("BioMapAI", "Xiong et al.",
         ("Plasma metabolomics · repeated visits", "136 ME/CFS · 79 controls at baseline"),
         [("QC957 · 957 input features", "Provider-imputed plasma intensities"),
          ("Log₂ transform", "955 analytes with baseline variation"),
          ("Chemical annotation", "SUPER_PATHWAY / SUB_PATHWAY")],
         ("Immune markers, Quest chemistry,", "microbial species and KEGG functions.")),
    ]
    for x, (name, source, inp, steps, details) in zip(xcols, branches):
        panel(x, 29.2, width, 57.3, "#F5F7F8", "#B7C3C9")
        label(x+2.65, 33.5, name, 10.5, INK, True)
        label(x+width-2.65, 33.65, source, 7.4, MUTED, ha="right")
        label(x+2.65, 39, inp[0], 7.55, INK, max_width=52)
        label(x+2.65, 43.2, inp[1], 7.55, INK, max_width=52)
        line(x+2.6, 46.15, x+width-2.6, 46.15, "#CFD7DB", .55)
        for idx, (a, b) in enumerate(steps):
            y = 50.25 + 9.2*idx
            if idx < 2:
                arrow(x+3.55, y+.75, x+3.55, y+7.6, "#8798A2", 4.7)
            ax.plot(x+3.55, y, "o", markersize=2.75, color=GRAY)
            label(x+6.2, y, a, 7.45, INK, True, width-8)
            label(x+6.2, y+3.85, b, 7.38, MUTED, max_width=width-8)
        line(x+2.6, 76.1, x+width-2.6, 76.1, "#CFD7DB", .55)
        for j, txt in enumerate(details):
            label(x+2.65, 79.55+j*3.7, txt, 7.05, MUTED, max_width=width-5)
        arrow(x+width/2, 86.55, x+width/2, 89.45, GRAY)

    heading("B", "Build a donor vector from biological blocks", 93.9, BLUE)
    vectors = [
        ("8 Hallmark domains", "22", "coordinates per donor"),
        ("8 Hallmark domains per cell type", "22–28", "coordinates per donor–visit"),
        ("9 families + 1 unannotated block", "207", "coordinates per donor–visit"),
    ]
    for x, (blocks, dim, scope) in zip(xcols, vectors):
        panel(x, 98.1, width, 14.45, "#EBF3F7", "#A5C4D4")
        label(x+2.5, 101.75, blocks, 7.45, BLUE, True, width-5)
        label(x+2.5, 108.35, dim, 11.4, BLUE, True)
        dx = {"22":7.7, "22–28":14.8, "207":10.7}[dim]
        label(x+2.5+dx, 108.7, scope, 7.25, MUTED, max_width=width-dx-4)
    # The shared connector leads to a workflow, never to a pooled participant matrix.
    for mid in centre:
        line(mid, 112.65, mid, 114.25, BLUE, .7)
    line(centre[0], 114.25, centre[-1], 114.25, BLUE, .7)
    arrow(centre[1], 114.25, centre[1], 115.8, BLUE)
    label(WIDTH/2, 118.05, "Centre features at the pooled baseline and scale by SD, except for microbial species and KEGG.", 
          7.7, BLUE, True, 176, "center")
    label(WIDTH/2, 121.55, "Microbial profiles retain their centred Hellinger scale. Fit PCA within each biological block and context.",
          7.65, MUTED, max_width=176, ha="center")
    label(WIDTH/2, 125.05, "Retain ≥80% of variance per block and concatenate scores. Project follow-up samples onto baseline axes.",
          7.65, MUTED, max_width=176, ha="center")
    arrow(WIDTH/2, 127.15, WIDTH/2, 129.5, BLUE)
    heading("C", "Common geometric analysis", 132.35, TEAL, "Apply each module where the design supports it")
    # Tiles share a border and colour code. Scope is stated within each tile.
    tiles = [(3,137.05),(92.8,137.05),(3,162.1),(92.8,162.1)]
    for x,y in tiles:
        panel(x, y, 87.2, 23.6, "#EAF5F1", "#9CBFB7")
    def tile(i,title,lines):
        x,y=tiles[i-1]
        label(x+2.5,y+3.7,str(i),8.35,TEAL,True)
        label(x+6.8,y+3.7,title,8.85,TEAL,True,78)
        for j,s in enumerate(lines):
            label(x+2.7,y+9+j*4.05,s,7.65,INK,max_width=82)
    tile(1,"Interindividual dispersion",[
        "RMS of all within-group pairwise distances.",
        "Compare groups and partition dispersion by block."])
    label(5.7, 156.8, r"$R=D_P/D_C$" + "     " + r"$R^2=\sum_b w_b R_b^2$",
          8.8, TEAL, max_width=80)
    tile(2,"Feature attribution · BioMapAI",[
        "Reconstruct standardised analytes in selected families.",
        "Fit B6 and pantothenate/CoA subfamilies separately."])
    label(95.5,156.8,r"$\Delta_j=2[\mathrm{Var}_P(\hat{x}_j)-\mathrm{Var}_C(\hat{x}_j)]$",
          8.75,TEAL,max_width=82)
    tile(3,"Molecular radius and direction",[])
    label(5.7,171.25,"Measure displacement from the baseline",7.65)
    label(5.7,175.3,"control centre, signed position and angle.",7.65)
    label(5.7,182.05,r"$v_i=z_i-c,\quad r_i=\Vert v_i\Vert,\quad u_i=v_i/r_i$",8.5,TEAL)
    # Schematic vectors, without observed scales or fitted data.
    cx,cy=70.3,181.3
    arrow(cx,cy,84.5,177.1,TEAL,6.2)
    arrow(cx,cy,76.35,168.05,TEAL,6.2)
    ax.plot(cx,cy,"o",markersize=2.8,color=TEAL)
    ax.add_patch(Arc((cx,cy),9.3,9.3,angle=0,theta1=294.55,theta2=343.52,color=TEAL,lw=.7))
    label(cx-.8,cy+2.05,r"$c$",7.3,TEAL,ha="right")
    label(75.9,176.55,r"$\theta$",7.15,TEAL)
    tile(4,"Persistence and correspondence",[
        "Repeat visits: own vs other same-group follow-ups",
        "and rotation between visits (Vu, BioMapAI).",
        "Matched assays: shared neighbours and correlations",
        "of molecular radii (BioMapAI)."])

    arrow(WIDTH/2, 186.15, WIDTH/2, 190.0, TEAL)
    heading("D","What the framework measures",193.05,OCHRE)
    # Identify the resource at each output so that no cross-cohort matching is implied.
    outputs = [
        ("Transcriptomic heterogeneity",[
         "Gardella: dispersion by domain,",
         "global vs block-wise PCA, and",
         "radius or direction vs VO₂peak.",
         "Vu: cell-specific dispersion,",
         "rotation and donor recognisability",
         "after exercise."]),
        ("Metabolomic heterogeneity",[
         "BioMapAI: dispersion by family",
         "and chemical contributions to",
         "the cofactor and energy contrasts.",
         "Repeat visits: within-person",
         "persistence by metabolic family."]),
        ("Cross-modal and functional",[
         "BioMapAI: compare matched assays.",
         "Test whether baseline RAND-36",
         "adds predictive value for follow-up",
         "profiles in held-out patients.",
         "Gardella: link molecular coordinates",
         "to measured aerobic capacity."]),
    ]
    for x,(h,rows) in zip(xcols,outputs):
        panel(x,197.55,width,31.4,"#FCF3E8","#D8BE9F")
        label(x+2.4,201.7,h,8.1,OCHRE,True,width-4.8)
        for j,s in enumerate(rows):
            label(x+2.45,207+j*3.72,s,7.38,INK,max_width=width-4.8)
    line(3,232.8,180,232.8,"#D0DADF",.65)
    label(3,236,"Each context has its own coordinate space. The two RNA resources share 40 donors.",7.7,MUTED)
    label(3,239.7,"Individual linkage to BioMapAI was unavailable. Cross-resource comparisons concern biological themes.",7.7,MUTED)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for entry, maximum in checks:
        mm = entry.get_window_extent(renderer).width * 25.4 / fig.dpi
        if mm > maximum + .10:
            raise ValueError(f"Text spans {mm:.1f} mm in {maximum:.1f} mm: {entry.get_text()}")
    out.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"{NAME}.{ext}", dpi=600, facecolor="white")
    fig.savefig(out / f"{NAME}_preview.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("."))
    draw(parser.parse_args().out)

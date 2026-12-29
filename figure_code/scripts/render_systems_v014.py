"""Render D138 Figure 2 from the accompanying aggregate data."""
import argparse
from pathlib import Path
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

INK = "#203749"
MUTED = "#4a5c67"
GRID = "#d7dfe3"
GRAY = "#637483"
OCHRE = "#a55528"
TEAL = "#256781"
LIGHT_TEAL = "#a6c7d2"
LIGHT_OCHRE = "#dfb494"
FOCAL = ("Cofactors and Vitamins", "Energy")
WIDTH = 172  # millimetres at article size


def new_figure(height):
    return plt.figure(figsize=(WIDTH / 25.4, height / 25.4), facecolor="white")


def axes(fig, x, y, width, height):
    """Position an axes in millimetres, measured from the top-left page corner."""
    h = fig.get_figheight() * 25.4
    return fig.add_axes([x / WIDTH, 1 - (y + height) / h, width / WIDTH, height / h])


def text(fig, x, y, content, size=8, **kwargs):
    fig.text(x/WIDTH, 1-y/(fig.get_figheight()*25.4), content,
             va="center", fontsize=size, **kwargs)


def panel_title(fig, x, y, letter, title):
    text(fig, x, y, letter, 9.5, weight="bold", color=INK)
    text(fig, x + 5.5, y, title, 9.5, weight="bold", color=INK)


def style(ax):
    ax.set_axisbelow(True)
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#96a4ac")
    ax.spines["bottom"].set_linewidth(0.55)
    ax.tick_params(axis="x", length=2.6, width=0.5, pad=2.4, color=MUTED)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.xaxis.label.set_color(INK)


def export(fig, out, stem):
    out.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)


def systems(data, out):
    combined = pd.read_csv(data / "combined_profile.csv").iloc[0]
    bands = pd.read_csv(data / "A4_simultaneous_refit.csv").set_index("system")
    weights = pd.read_csv(data / "S19_weights.csv").set_index("system")
    order = ["ALL", *weights.index]
    assert (combined["context"], combined["system"], combined.P, combined.C) == ("QC957", "ALL", 136, 79)
    assert weights.index.is_unique and bands.index.is_unique
    assert bands.index.sort_values().equals(weights.index.sort_values()) and len(bands) == 10
    assert weights.patients.eq(136).all() and weights.controls.eq(79).all()
    assert bands.valid_joint_draws.eq(2000).all() and bands["mode"].eq("refit_B2").all()
    assert (bands.simul95_low < bands.observed_R).all() and (bands.observed_R < bands.simul95_high).all()
    assert set(bands.index[(bands.simul95_low > 1) | (bands.simul95_high < 1)]) == set(FOCAL)
    np.testing.assert_allclose(weights.control_weight.sum(), 1)
    np.testing.assert_allclose(bands.loc[weights.index, "observed_R"], weights.block_rms_ratio)
    fig = new_figure(145)
    panel_title(fig, 1, 4, "A", "Plasma metabolite dispersion")
    panel_title(fig, 101, 4, "B", "Control dispersion weights")
    a = axes(fig, 39, 9.5, 56, 51.5)
    b = axes(fig, 102, 9.5, 66.5, 51.5)
    display = {"ALL": "Combined profile", "Cofactors and Vitamins": "Cofactors & vitamins",
               "Energy": "Energy metabolites", "Partially Characterized Molecules": "Partially characterised"}
    for ax in (a, b):
        style(ax)
        ax.set_ylim(len(order)-0.55, -0.55)
        ax.grid(axis="x", color=GRID, linewidth=.45, alpha=.6)
    a.axvline(1, color=MUTED, linewidth=.9, zorder=1)
    for i, name in enumerate(order):
        if name == "ALL":
            ratio = combined.ratio
            colour, marker, right = GRAY, "D", ratio
        else:
            row = bands.loc[name]
            ratio, right = row.observed_R, row.simul95_high
            colour = TEAL if name == "Energy" else OCHRE if name == "Cofactors and Vitamins" else GRAY
            marker = "v" if ratio < 1 else "^"
            a.hlines(i, row.simul95_low, row.simul95_high, color=colour, linewidth=1.2)
        a.scatter(ratio, i, s=25, color=colour, marker=marker, zorder=3, linewidths=.35)
        if name in ("ALL", *FOCAL):
            a.annotate(f"{ratio:.3f}", (right, i), xytext=(4.5, 0), textcoords="offset points",
                       va="center", fontsize=7.25, color=colour, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=0.1))
        if name != "ALL":
            value = 100 * weights.at[name, "control_weight"]
            b.barh(i, value, height=.47, color=colour)
            b.text(value+.65, i, f"{value:.2f}%", va="center", fontsize=7.2,
                   color=INK, weight="bold" if name in ("Lipid", *FOCAL) else "normal")
    a.set(yticks=range(len(order)), yticklabels=[display.get(x,x) for x in order],
          xlim=(.55,1.60), xticks=[.6,.8,1.,1.2,1.4], xlabel="RMS ratio (ME/CFS / controls)")
    for lab, key in zip(a.get_yticklabels(),order):
        if key in ("ALL",*FOCAL):
            lab.set_fontweight("bold")
    b.set(yticks=[],xlim=(0,47.5),xticks=[0,10,20,30,40],
          xlabel="Share of total control squared dispersion (%)")
    text(fig, 1, 73.6, "Approx. simultaneous 95% sensitivity bands · 2,000 PCA refits", 7.1, color=MUTED)
    both = weights.loc[list(FOCAL),"control_weight"].sum()*100
    text(fig,169,73.6,f"Cofactors + energy = {both:.2f}% of control total",7.4,color=INK,weight="bold",ha="right")

    raw = pd.read_csv(data / "geometria_RNA.csv")
    sub = raw[raw.representation.str.startswith("system/")].copy()
    sub["domain"] = sub.representation.str.removeprefix("system/")
    domain_keys = ["cellular component","DNA damage","development","immune","metabolic","pathway","proliferation","signaling"]
    domains = ["Cellular component","DNA damage","Development","Immune","Metabolic","Pathway","Proliferation","Signaling"]
    specimens = ["plasma","B","CD4T","CD8T","Monocytes","NK"]
    mat = sub.pivot(index="domain",columns="context",values="ratio").loc[domain_keys,specimens]
    assert len(sub) == mat.size == 48 and np.isfinite(mat.to_numpy()).all()
    panel_title(fig,1,81,"C","Dispersion by transcriptomic domain and specimen")
    c = axes(fig,35.5,99,109.5,43)
    cmap = LinearSegmentedColormap.from_list("RMS", ["#76a9ba","#ffffff","#d59569"])
    scale=TwoSlopeNorm(vmin=.5,vcenter=1.,vmax=1.5)
    # Use vector polygons so SVG and PDF retain every cell and annotation.
    img=c.pcolormesh(np.arange(7),np.arange(9),mat.to_numpy(),cmap=cmap,norm=scale,
                     edgecolors="white",linewidth=.6,zorder=0)
    c.set(xlim=(0,6),ylim=(8,0),yticks=np.arange(8)+.5,yticklabels=domains,
          xticks=np.arange(6)+.5,xticklabels=["Plasma cfRNA","B cells","CD4 T","CD8 T","Monocytes","NK"])
    c.xaxis.tick_top();c.tick_params(axis="both",length=0,pad=2.8)
    c.spines[:].set_visible(False)
    for y,row in enumerate(mat.to_numpy()):
        for x,val in enumerate(row):
            c.text(x+.5,y+.5,f"{val:.2f}",ha="center",va="center",fontsize=7.5,color=INK,
                   fontweight="bold" if domain_keys[y]=="metabolic" else "normal")
    iy=domain_keys.index("metabolic")
    c.add_patch(Rectangle((.01,iy+.025),5.98,.95,fill=False,edgecolor=MUTED,linewidth=.75))
    c.get_yticklabels()[iy].set_fontweight("bold")
    for i,j,label in [(0,1,"Gardella"),(1,6,"Vu")]:
        l=35.5+109.5*i/6;rr=35.5+109.5*j/6
        text(fig,(l+rr)/2,87.6,label,7.6,ha="center",color=MUTED,weight="bold")
        rect=axes(fig,l+.6,90.3,rr-l-1.2,.12)
        rect.set_facecolor("#9baab0");rect.set_xticks([]);rect.set_yticks([]);rect.spines[:].set_visible(False)
    cbar=fig.colorbar(img,cax=axes(fig,151,101.5,2.8,38),ticks=[.5,.75,1,1.25,1.5])
    cbar.solids.set_rasterized(False)
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(labelsize=7,length=2,pad=2)
    text(fig,150,96.5,"RMS ratio",7.2,color=MUTED)

    export(fig, out, "Fig1_systems")
    fig = new_figure(42)
    pca=raw[raw.context.eq("plasma")].set_index("representation")
    assert pca.index.is_unique
    pair=pca.loc[["global","block80"]]
    assert pair.dimensions.nunique()==1
    text(fig,1,5,"Geometry preservation in plasma cfRNA",9.5,weight="bold",color=INK)
    text(fig,1.2,10.65,
         f"{int(pca.at['original','dimensions'])} original Hallmark scores → "
         f"{int(pair.dimensions.iloc[0])} retained coordinates in both representations",7.55,color=MUTED)
    text(fig,1.2,18.1,"Original five-neighbour memberships retained",7.8,weight="bold",color=INK)
    text(fig,112,18.1,"Pairwise distance rank correlation",7.8,weight="bold",color=INK)
    d=axes(fig,26.5,21.4,71.2,11.6);style(d)
    d.set(xlim=(0,100),ylim=(1.5,-.5),yticks=[0,1],yticklabels=["Global PCA","Block-wise PCA"],
          xticks=[0,25,50,75,100],xticklabels=["0","25","50","75","100%"])
    for i,(_,r) in enumerate(pair.iterrows()):
        d.barh(i,100*r.top5,height=.62,color=GRAY)
        d.text(100*r.top5-1.5,i,f"{100*r.top5:.1f}%",ha="right",va="center",
               color="white",fontsize=7.3,fontweight="bold")
        text(fig,132,21.4+(i+.5)*11.6/2,f"{r.rho_dist:.4f}",8.5,
             color=INK,ha="center",weight="bold")
    export(fig, out, "SFig8_geometry")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--out", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1795996800")
    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":7.7, "axes.labelsize":7.55,
                             "axes.labelcolor":INK, "text.color":INK, "xtick.color":INK,
                             "ytick.color":INK, "mathtext.fontset":"dejavusans", "pdf.fonttype":42,
                             "svg.fonttype":"none", "svg.hashsalt":"D138-v013-F2"})
        systems(args.data, args.out)

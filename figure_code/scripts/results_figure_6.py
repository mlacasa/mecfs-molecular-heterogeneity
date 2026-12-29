"""Draw Figure 6 from the archived Gardella aggregate tables (no participant records)."""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
AGGREGATES = ROOT / "aggregates"
OUTPUT = ROOT / "outputs" / "figures"
STEM = "Fig5_physiology"
PAPER_W, PAPER_H = 172, 162  # millimetres, intended two-column print size
INK, MUTED, GRID = "#203745", "#415560", "#D8E1E4"
GROUPS = (("P", "ME/CFS", "#A24E22", "o"), ("C", "Controls", "#206784", "s"))
BANDS = ["1–2", "3", "4–5"]
# Original release intervals merged as in docs/supplement.md and
# applications/peak_versions/oxygen_version_check.py.
BAND_INTERVALS = dict(zip(BANDS, ["(0, 20]", "(20, 25]", "(25, 50]"]))

PATHWAY_NAMES = {
    "FATTY_ACID_METABOLISM": "Fatty-acid metabolism",
    "XENOBIOTIC_METABOLISM": "Xenobiotic metabolism",
    "OXIDATIVE_PHOSPHORYLATION": "Oxidative phosphorylation",
    "CHOLESTEROL_HOMEOSTASIS": "Cholesterol homeostasis",
    "HEME_METABOLISM": "Heme metabolism",
    "GLYCOLYSIS": "Glycolysis",
    "BILE_ACID_METABOLISM": "Bile-acid metabolism",
}
ORDINATIONS = {
    "global_radius": "Global radius",
    "metabolic_radius": "Metabolic radius",
    "signed_PC1": "Signed PC1",
    "unit_PC1": "Unit PC1",
}
SITES = {"all": "All sites", "omit_ITH": "Omit Ithaca", "omit_LA": "Omit Los Angeles", "omit_NYC": "Omit New York"}


def signed(value):
    return f"{value:+.3f}".replace("-", "−")


def read_inputs():
    assoc = pd.read_csv(AGGREGATES / "pc1_associations.csv")
    continuous = assoc.loc[assoc["release"].eq("continuous")].set_index(["group", "subset", "measure"])
    bands = pd.read_csv(AGGREGATES / "pc1_peak_bands.csv").set_index(["group", "peak_band"])
    loadings = pd.read_csv(AGGREGATES / "pc1_loadings.csv").set_index("pathway")
    axes = pd.read_csv(AGGREGATES / "axis_loadings.csv")
    original = axes.loc[axes["axis"].str.casefold().eq("metabolic pc1")].copy()
    original["pathway"] = original["pathway"].str.removeprefix("HALLMARK_")
    original = original.set_index("pathway")
    if not (continuous.index.is_unique and bands.index.is_unique and loadings.index.is_unique):
        raise ValueError("Non-unique archived aggregate keys")
    if set(loadings.index) != set(PATHWAY_NAMES) or set(original.index) != set(PATHWAY_NAMES):
        raise ValueError("Unexpected metabolic PC1 feature set")
    np.testing.assert_allclose(loadings.loading, original.loc[loadings.index, "loading"], atol=1e-8)
    if original.variance_fraction.nunique() != 1 or (loadings.loading <= 0).any():
        raise ValueError("Unexpected variance fraction or orientation")
    for group, _, _, _ in GROUPS:
        summaries = bands.loc[group].reindex(BANDS)
        if summaries.isna().any().any() or not ((summaries.q25 <= summaries["median"]) &
                                                (summaries["median"] <= summaries.q75)).all():
            raise ValueError("Incomplete ordinal band summaries")
        if summaries.n.sum() != continuous.loc[(group, "all", "unit_PC1"), "n"]:
            raise ValueError("Ordinal and numerical field counts disagree")
    return continuous, bands, loadings.sort_values("loading", ascending=False), original.variance_fraction.iloc[0]


def canvas_text(fig, x, y, text, size, *, weight="normal", colour=INK, ha="left"):
    return fig.text(x/PAPER_W, 1-y/PAPER_H, text, fontsize=size, fontweight=weight,
                    color=colour, ha=ha, va="center", linespacing=1.12)


def make_axes(fig, x, y, width, height):
    return fig.add_axes([x/PAPER_W, 1-(y+height)/PAPER_H, width/PAPER_W, height/PAPER_H])


def panel_heading(fig, letter, title, x, y):
    canvas_text(fig, x, y, letter, 11.3, weight="bold")
    canvas_text(fig, x+5.8, y, title, 9.4, weight="bold")


def correlation_rows(ax, labels, pvalues, cvalues):
    ticks = np.arange(len(labels))
    ax.set(xlim=(-.65,.65), ylim=(len(labels)-.45,-.54))
    ax.set_xticks([-.6,-.3,0,.3,.6], labels=["−0.6","−0.3","0","0.3","0.6"])
    ax.set_yticks(ticks, labels)
    ax.axvline(0, color="#637883", lw=.85, zorder=1)
    for y in ticks:
        ax.axhline(y, color=GRID, lw=.45, zorder=0)
    for (_, _, colour, marker), shift, values in zip(GROUPS, [-.18,.18], (pvalues,cvalues)):
        for pos, value in enumerate(values):
            if not np.isfinite(value) or not -.65 < value < .65:
                raise ValueError(f"Point outside the fixed adjusted-correlation scale: {value}")
            ax.plot(value, pos+shift, marker=marker, ms=4.45, mec="white", mew=.45,
                    color=colour, ls="none", zorder=4)
            ax.annotate(signed(value), (value,pos+shift), xytext=(4.2,0),
                        textcoords="offset points", va="center", ha="left",
                        fontsize=7.1, weight="bold", color=colour, zorder=5,
                        bbox={"facecolor":"white","edgecolor":"none","pad":.18})
    ax.tick_params(axis="y", length=0, pad=2.3, labelsize=7.0)
    ax.tick_params(axis="x", length=2.2, pad=2.5, labelsize=7.0)
    ax.spines["left"].set_visible(False)


def draw():
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1795996800")
    plt.rcParams.update({
        "font.family":"DejaVu Sans", "font.size":7.5, "text.color":INK,
        "axes.edgecolor":"#9AAAB0", "axes.linewidth":.65, "axes.labelcolor":INK,
        "xtick.color":MUTED, "ytick.color":MUTED, "axes.spines.right":False,
        "axes.spines.top":False, "pdf.fonttype":42, "svg.fonttype":"none",
        "svg.hashsalt":"D138-Results-Fig6", "figure.facecolor":"white",
        "savefig.facecolor":"white",
    })
    assoc, bands, loadings, fraction = read_inputs()
    fig = plt.figure(figsize=(PAPER_W/25.4,PAPER_H/25.4))
    legend_handles = [Line2D([],[],ls="none",marker=m,color=col,markersize=4.9,label=lab)
                      for _,lab,col,m in GROUPS]
    fig.legend(handles=legend_handles,loc="center",bbox_to_anchor=(.50,.973),
               frameon=False,ncols=2,columnspacing=1.6,handletextpad=.4,fontsize=8.3)
    panel_heading(fig,"A","Radius versus metabolic PC1",1.4,12)
    panel_heading(fig,"B","Unit PC1 by released VO₂peak band",89.0,12)
    canvas_text(fig,1.4,16.6,"Peak uptake by radius and position",7.3,colour=MUTED)
    canvas_text(fig,89.0,16.6,"Median and interquartile range",7.3,colour=MUTED)
    a = make_axes(fig,27,19.2,58,39.2)
    as_values = [[assoc.loc[(g,"all",measure),"partial"] for measure in ORDINATIONS]
                 for g,_,_,_ in GROUPS]
    correlation_rows(a,list(ORDINATIONS.values()),*as_values)
    a.axhline(1.5,color="#82939C",lw=.65,zorder=1)
    canvas_text(fig,50.5,69.1,"Adjusted rank correlation with first-test VO₂peak",7.65,ha="center")

    b = make_axes(fig,104.9,19.2,64.4,39.2)
    b.axhline(0,color="#92A1A7",lw=.7,zorder=1)
    for y in [-.2,.2]:
        b.axhline(y,color=GRID,lw=.47,zorder=0)
    for (group,_,col,m),offset in zip(GROUPS,[-.115,.115]):
        t=bands.loc[group].reindex(BANDS)
        med=t["median"]
        b.errorbar(np.arange(len(t))+offset,med,yerr=[med-t.q25,t.q75-med],
                   fmt=m,color=col,ms=4.8,mec="white",mew=.6,elinewidth=1.0,capsize=3.4,zorder=3)
    labels=[f"{BAND_INTERVALS[band]}\n{bands.loc[('P',band),'n']:.0f} / {bands.loc[('C',band),'n']:.0f}"
            for band in BANDS]
    b.set_xticks(range(3),labels)
    b.set(xlim=(-.5,2.5),ylim=(-.38,.38))
    b.set_yticks([-.2,0,.2])
    b.set_ylabel("Unit PC1 coordinate",labelpad=2.8,fontsize=7.45)
    b.tick_params(length=2.2,pad=2.5,labelsize=7.05)
    canvas_text(fig,136.2,70.9,"Released band and number of donors (P / C)",7.45,ha="center")

    panel_heading(fig,"C","Composition of metabolic PC1",1.4,81)
    canvas_text(fig,1.4,86.4,f"PC1 explains {fraction:.1%} of pooled baseline block variance.",7.2,colour=MUTED)
    canvas_text(fig,1.4,92.6,"Hallmark pathway",7.1,weight="bold")
    canvas_text(fig,47.7,92.6,"PC1 loading",7.1,weight="bold",ha="right")
    canvas_text(fig,73.6,92.6,"Adjusted rank correlation",7.1,weight="bold",ha="center")
    c = make_axes(fig,50.4,96.2,46.1,50.3)
    pathways = list(loadings.index)
    path_rho = [[assoc.loc[(g,"all",name),"partial"] for name in pathways] for g,_,_,_ in GROUPS]
    correlation_rows(c,[""]*len(pathways),*path_rho)
    # Coordinate labels and loadings share the dot plot's row locations.
    for i,name in enumerate(pathways):
        y = 96.2+(i+.54)*50.3/(len(pathways)+.09)
        weight = "bold" if i < 3 else "normal"
        canvas_text(fig,1.4,y,PATHWAY_NAMES[name],7.0,weight=weight)
        canvas_text(fig,47.7,y,f"{loadings.loc[name,'loading']:.3f}",7.15,ha="right")
    canvas_text(fig,1.4,157.8,"Correlations refer to each original Hallmark score separately.",7.2,colour=MUTED)
    panel_heading(fig,"D","Sensitivity to recruitment site",99.5,81)
    canvas_text(fig,99.5,86.4,"Unit PC1 with covariates refitted",7.2,colour=MUTED)
    d = make_axes(fig,123.0,96.2,46.8,50.3)
    subset_labels=[f"{label}\n{assoc.loc[('P',subset,'unit_PC1'),'n']:.0f} / "
                   f"{assoc.loc[('C',subset,'unit_PC1'),'n']:.0f}" for subset,label in SITES.items()]
    values = [[assoc.loc[(g,subset,"unit_PC1"),"partial"] for subset in SITES] for g,_,_,_ in GROUPS]
    correlation_rows(d,subset_labels,*values)
    canvas_text(fig,145.4,157.8,"Adjusted rank correlation (unit PC1)",7.1,ha="center")

    OUTPUT.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf","svg","png"):
        fig.savefig(OUTPUT/f"{STEM}.{ext}",dpi=600)
    plt.close(fig)


def main():
    with plt.rc_context():
        plt.rcdefaults()
        draw()


if __name__ == "__main__":
    main()

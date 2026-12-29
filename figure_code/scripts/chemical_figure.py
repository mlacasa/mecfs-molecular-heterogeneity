"""Render the chemical attribution figure from the distributed aggregate tables.

From the companion root: python scripts/chemical_figure.py
"""
from pathlib import Path
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AGG = ROOT / "aggregates"
TABLES = ROOT / "outputs" / "tables"
OUT = ROOT / "outputs" / "figures"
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


def export(fig, stem):
    OUT.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)


def attribution():
    chemicals=pd.read_csv(AGG/"metabolites_projected.csv")
    all_cof=chemicals[chemicals.family.eq("Cofactors and Vitamins")]
    cof=all_cof.nlargest(9,"absolute_fraction").sort_values("signed_fraction",ascending=False)
    energy=chemicals[chemicals.family.eq("Energy")].sort_values("signed_fraction",ascending=False)
    focus=["succinate","fumarate","malate"]
    assert len(energy)==9 and len(all_cof)==32 and set(energy.head(3).axis)==set(focus)
    assert all_cof.loc[all_cof.pc1_loading.abs().idxmax(),"axis"]=="pyridoxate"
    for _,g in chemicals.groupby("family"):
        np.testing.assert_allclose(g.signed_fraction,g.delta_pair_squared/g.delta_pair_squared.sum())
    three=energy.loc[energy.axis.isin(focus),"signed_fraction"].sum()*100
    pyrid=100*cof.set_index("axis").at["pyridoxate","signed_fraction"]
    fig=new_figure(151)
    panel_title(fig,1,4,"A","Energy metabolites")
    panel_title(fig,87,4,"B","Cofactors and vitamins")
    text(fig,1.2,10.5,"Succinate, fumarate and malate account for",7.4,color=MUTED)
    text(fig,1.2,14.65,f"{three:.1f}% of the net reduction in energy RMS².",8.1,color=TEAL,weight="bold")
    text(fig,87.2,10.5,f"Nine of {len(all_cof)} analytes. Pyridoxate has the largest",7.4,color=MUTED)
    text(fig,87.2,14.65,f"absolute PC1 loading and {pyrid:.1f}% of the net family contrast.",7.4,color=MUTED)
    short={"aconitate [cis or trans]":"Aconitate","alpha-ketoglutarate":"α-Ketoglutarate",
           "oxalate (ethanedioate)":"Oxalate","succinylcarnitine (C4-DC)":"Succinylcarnitine",
           "2-O-methylascorbic acid":"2-O-Methylascorbic acid"}
    for x,rows,focus_names,colour,pale in [(37,energy,focus,TEAL,LIGHT_TEAL),
             (126,cof,["pyridoxal","pyridoxate","pantothenate"],OCHRE,LIGHT_OCHRE)]:
        ax=axes(fig,x,19.3,43.6,52);style(ax)
        ax.axvline(0,color=MUTED,linewidth=.85)
        for j,(_,row) in enumerate(rows.iterrows()):
            value=row.signed_fraction*100
            selected=row.axis in focus_names
            ax.barh(j,value,height=.56,color=colour if selected else pale)
            ax.annotate(f"{value:.1f}".replace("-","−"),(value,j),xytext=(2.2 if value>=0 else -2.2,0),
                        textcoords="offset points",ha="right" if value<0 else "left",va="center",
                        fontsize=7.1,color=INK,weight="bold" if selected else "normal")
        lab=[short.get(s,s[0].upper()+s[1:]) for s in rows.axis]
        ax.set(xlim=(-15,35),xticks=[-10,0,10,20,30],ylim=(len(rows)-.45,-.60),
               yticks=range(len(rows)),yticklabels=lab)
        ax.tick_params(axis="y",labelsize=7.25)
        for tick,s in zip(ax.get_yticklabels(),rows.axis):
            if s in focus_names:tick.set_fontweight("bold")
    text(fig,WIDTH/2,80.8,"Signed share of the net family contrast in squared RMS distance (%)",
         7.75,ha="center",color=INK)

    fam=pd.read_csv(AGG/"source_T2_dispersion.csv").set_index("Family or subfamily")
    assert fam.index.is_unique
    hierarchy=[("Cofactors and vitamins",False),("Vitamin B6",True),("Pantothenate and CoA",True),
               ("Nicotinate and nicotinamide",True),("Energy",False),("TCA cycle",True)]
    assert set(fam.index)=={name for name,_ in hierarchy}
    panel_title(fig,1,90.2,"C","Dispersion within families and their subfamilies")
    text(fig,1.2,96.3,"Lines show leave-one-donor-out ranges. Labels show the percentage difference from controls.",7.55,color=MUTED)
    ypos=np.array([0.,1.,2.,3.,4.35,5.35])
    ax=axes(fig,63,100.2,105,39.7);style(ax)
    ax.set(xlim=(.55,2.19),ylim=(5.95,-.55),yticks=[],
           xticks=np.arange(.6,2.01,.2),xlabel="Within-group RMS ratio (ME/CFS / controls)")
    ax.axvline(1,color=MUTED,linewidth=.9,zorder=1)
    ax.grid(axis="x",color=GRID,linewidth=.45,alpha=.6)
    for y,(name,child) in zip(ypos,hierarchy):
        r=fam.loc[name]
        v,lo,hi=r[["RMS ratio","Omission min","Omission max"]]
        assert lo <= v <= hi
        colour=OCHRE if v>1 else TEAL
        # Diamonds mark parent families; circles show their separately fitted subfamilies.
        ax.hlines(y,lo,hi,color=colour,linewidth=1.35,zorder=2)
        ax.scatter(v,y,s=19 if child else 38,marker="o" if child else "D",color=colour,
                   zorder=3,edgecolor="white",linewidth=.4)
        ax.annotate(f"{100*(v-1):+.1f}%".replace("-","−"),(hi,y),xytext=(3,0),textcoords="offset points",
                    va="center",fontsize=7.5,color=colour,weight="bold")
        display={"Energy":"Energy metabolites","Pantothenate and CoA":"Pantothenate / CoA"}.get(name,name)
        text(fig,10 if child else 1.2,100.2+(y+.55)*39.7/6.5,display,7.9,
             color=INK,weight="normal" if child else "bold")
    export(fig,"Fig2_attribution")


def main():
    # Reproducible vector metadata and text-rendering defaults, isolated from other displays.
    os.environ.setdefault("SOURCE_DATE_EPOCH","1795996800")
    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7.7,"axes.labelsize":7.55,
                             "axes.labelcolor":INK,"text.color":INK,"xtick.color":INK,
                             "ytick.color":INK,"mathtext.fontset":"dejavusans","pdf.fonttype":42,
                             "svg.fonttype":"none","svg.hashsalt":"D138-v010-F2-F3"})
        attribution()


if __name__=="__main__":
    main()

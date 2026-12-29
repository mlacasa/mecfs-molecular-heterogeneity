"""Render the paper's seven figures using only bundled, de-identified aggregate tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch, Circle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

BASE=Path(__file__).resolve().parents[1]
DATA=BASE/"aggregates"
INK="#1e3545"
NEUTRAL="#576e7a"
LIGHT="#d8e1e3"
ENERGY="#236c83"
COFACT="#a65228"
def read(name):return pd.read_csv(DATA/(name+".csv"))
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.labelcolor":INK,
 "text.color":INK,"xtick.color":INK,"ytick.color":INK,"axes.edgecolor":LIGHT,
 "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"ps.fonttype":42})
def save(fig,filename,schematic=False):
 path=BASE/"outputs"/"figures"/filename
 path.parent.mkdir(parents=True,exist_ok=True)
 fig.savefig(path.with_suffix(".pdf"),facecolor="white",bbox_inches="tight",pad_inches=.15)
 fig.savefig(path.with_suffix(".png"),facecolor="white",bbox_inches="tight",pad_inches=.15,dpi=350)
 plt.close(fig)
def heading(ax,title):
 ax.set_title(title,loc="left",fontweight="bold",fontsize=12.5,color=INK,pad=12)
def clean(ax):
 ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
 ax.grid(axis="x",color=LIGHT,linewidth=.6);ax.set_axisbelow(True)
def arrow(ax,a,b,color=NEUTRAL):
 ax.annotate("",xy=b,xytext=a,arrowprops=dict(arrowstyle="-|>",lw=1.4,color=color,shrinkA=0,shrinkB=1))

def modalities():
 t=read("todas_modalidades").query("scope=='five_common'")
 labels={"QC957":"Plasma metabolites","Immune":"Immune markers","Quest":"Blood chemistry","Species":"Microbial species","KEGG":"Microbial KEGG"}
 pairs=list(dict.fromkeys(zip(t.a,t.b)))
 fig,axs=plt.subplots(1,2,figsize=(8.6,4.28));fig.subplots_adjust(left=.43,right=.96,wspace=.44,top=.84,bottom=.13)
 for ax,key,title in zip(axs,["radius_rho","top5"],["A   Radius correlation","B   Shared neighbours"]):
  heading(ax,title)
  for i,(a,b) in enumerate(pairs):
   for j,g in enumerate(["P","C"]):
    v=t[(t.group==g)&(t.a==a)&(t.b==b)][key].item()
    # Common scale for both diagnostic groups in each panel; cell text gives the exact value.
    norm=(abs(v) if key=="radius_rho" else min(v/.30,1))
    shade=plt.get_cmap("Blues")(0.04+0.82*norm)
    ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,facecolor=shade,edgecolor="white",lw=2))
    ax.text(j,i,(f"{v:.3f}" if key=="radius_rho" else f"{100*v:.1f}%"),ha="center",va="center",fontsize=10,color="white" if norm>.70 else INK)
  ax.set(xlim=(-.5,1.5),ylim=(len(pairs)-.5,-.5),xticks=[0,1],xticklabels=["ME/CFS","Controls"],yticks=range(len(pairs)),yticklabels=([labels[a]+" / "+labels[b] for a,b in pairs] if ax is axs[0] else [""]*len(pairs)))
  ax.tick_params(length=0);ax.spines[:].set_visible(False)
 save(fig,"Fig4_modalities")

def oxygen():
 t=read("oxygen_by_radius").query("representation=='block80'");b=read("oxygen_current_bins")
 fig,ax=plt.subplots(figsize=(8.7,3.15));fig.subplots_adjust(left=.32,right=.96,bottom=.22,top=.95)
 cats=[("Day-one peak","rho"),("Day-one peak, adjusted","partial"),("Current peak bands","rho_bins"),("Current bands, adjusted","partial_bins")]
 for i,(name,key) in enumerate(cats):
  for g,ofs,m in [("P",-.14,"o"),("C",.14,"s")]:
   v=(b[b.group==g] if "bins" in key else t[(t.group==g)&(t.sites=="all")])[key].item()
   ax.scatter(v,i+ofs,marker=m,s=47,facecolor=INK if g=="P" else "white",edgecolor=INK,zorder=3)
   ax.text(v+.055,i+ofs,f"{v:+.3f}",va="center",fontsize=9)
 ax.axvline(0,ls="--",lw=1,c=INK);ax.axhline(1.5,color=LIGHT);clean(ax)
 ax.set(ylim=(3.6,-.58),yticks=range(4),yticklabels=[c[0] for c in cats],xlim=(-1,1),xticks=[-1,-.5,0,.5,1],xlabel="Rank correlation with baseline cfRNA radius")
 leg=[Line2D([],[],marker=m,mfc=fc,c=INK,ls="",label=l) for m,fc,l in [("o",INK,"ME/CFS (63)"),("s","white","Controls (56)")]]
 ax.legend(handles=leg,loc="center left",bbox_to_anchor=(.72,.72),fontsize=9,frameon=False)
 save(fig,"SFig1_peak_radius")

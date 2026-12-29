"""Draw the repeated-visit comparison from BioMapAI and Vu."""
from pathlib import Path

from matplotlib.lines import Line2D
from figuras import read, save, plt, np, INK

def repeat_visits():
    p=read("persistence")
    names=["Cofactors and Vitamins","Energy","Vitamin B6 Metabolism"]
    p=p[((p.context=="QC957") & p.representation.isin(["system/"+n for n in names[:2]])) |
        ((p.context=="QC957sub") & (p.representation=="system/"+names[2]))].copy()
    p["label"]=p.representation.str.removeprefix("system/")
    c=read("seguimiento_celular").copy()
    c["label"]=c.context
    rows=[(p,names,["Cofactors & vitamins","Energy","Vitamin B6"]),
          (c,["B","CD4T","CD8T","Monocytes","NK"],["B cells","CD4 T","CD8 T","Monocytes","NK"])]
    fig,axes=plt.subplots(2,2,figsize=(9.2,6.35),layout="constrained",gridspec_kw={"height_ratios":[3,5]})
    for ri,(table,order,labels) in enumerate(rows):
        for ci,(metric,maximum,xlabel) in enumerate([("own_vs_other",100,"Own follow-up closer (%)"),("rotation_median",180,"Median within-person rotation (degrees)")]):
            ax=axes[ri,ci]
            if ci == 0:
                ax.axvline(50, color="#687c85", lw=.9, ls="--")
            for i,key in enumerate(order):
                for grp,mark,offset in [("P","o",-.158),("C","s",.158)]:
                    if ri==0 and ci==1 and key==names[2]:
                        continue
                    row=table[(table.label==key)&(table.group==grp)].iloc[0]
                    value=row[metric]*(100 if ci==0 else 1)
                    ax.scatter(value,i+offset,marker=mark,s=34,edgecolor="#A45328" if grp=="P" else "#236C83",facecolor="#A45328" if grp=="P" else "#236C83",zorder=4)
                    if ci==0:
                        left=(value>78 or 43<value<50)
                        ax.annotate(f"{value:.1f}",(value,i+offset),xytext=(-6 if left else 6,0),textcoords="offset points",va="center",ha="right" if left else "left",fontsize=8.5,weight="bold",color="#A45328" if grp=="P" else "#236C83")
            if ri==0 and ci==1: ax.text(2,2,"One axis (0° or 180°)",fontsize=8,va="center")
            ax.set(xlim=(-maximum*.025,maximum*1.025),ylim=(len(labels)-.5,-.5),yticks=range(len(labels)),yticklabels=labels if ci==0 else [],xlabel=xlabel)
            ax.grid(axis="x",alpha=.18);ax.tick_params(labelsize=8)
        axes[ri,0].set_title(["A   BioMapAI · observational visits","B   Vu · baseline to 24 h after exercise"][ri],loc="left",fontsize=11,fontweight="bold")
    axes[0,1].legend(handles=[Line2D([],[],ls="",marker=m,mfc=fc,c=fc,label=lab) for m,fc,lab in [("o","#A45328","ME/CFS"),("s","#236C83","Controls")]],loc="upper right",fontsize=9,frameon=True,facecolor="white",edgecolor="#cedbdf")
    save(fig,"Fig3_persistence")

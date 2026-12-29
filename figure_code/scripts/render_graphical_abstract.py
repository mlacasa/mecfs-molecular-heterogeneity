"""Reflow the scientific graphical abstract for display at native 130 x 52 mm (125 x 50 mm display) from the frozen tables."""
import argparse,csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

def rows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))

def one(records,**where):
    matches=[r for r in records if all(r[k]==v for k,v in where.items())]
    if len(matches)!=1: raise ValueError((where,len(matches)))
    return matches[0]

def create(data, out):
    blocks = rows(data / "S19_weights.csv")
    chemistry = rows(data / "A1_energy_trio.csv")
    follow = rows(data / "persistence.csv")
    cells = rows(data / "seguimiento_celular.csv")
    peak = rows(data / "pc1_associations.csv")
    predictions = rows(data / "A5_patient_cv.csv")
    errors = {model: float(one(predictions, scheme="5fold", group="P", model=model, repetitions="20", n="63")["RMSE"])
              for model in ("M3", "M4", "CV2")}
    assert errors["M4"] < errors["M3"] < errors["CV2"]
    total = float(one(rows(data / "combined_profile.csv"), system="ALL")["ratio"])
    cof = one(blocks, system="Cofactors and Vitamins")
    energy = one(blocks, system="Energy")
    trio = [float(one(chemistry, context="QC957", system="Energy", representation=rep)["fixed_trio_share"])
            for rep in ("PCA80", "No PCA")]
    peakrows = [one(peak, release="continuous", group="P", subset="all", measure=k)
                for k in ("global_radius", "signed_PC1", "unit_PC1")]
    fig=plt.figure(figsize=(130/25.4,52/25.4),facecolor="white",dpi=180)
    plt.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42,"svg.fonttype":"none"})
    ax=fig.add_axes([0,0,1,1]); w,h=fig.get_size_inches()*72
    ax.set(xlim=(0,w),ylim=(h-72/25.4,-72/25.4));ax.set_axis_off()
    ink="#183545"; muted="#415864"; ochre="#A45328";blue="#236C83";gray="#D2DBDF";teal="#166B65"
    texts=[]
    def txt(x,y,s,size=6.1,col=ink,bold=False,align="left"):
        t=ax.text(x,y,s,fontsize=size,ha=align,va="center",color=col,weight="bold" if bold else "normal")
        texts.append(t)
    def line(x,y,x2,y2,color=gray,lw=.45):
        ax.plot([x,x2],[y,y2],color=color,lw=lw,solid_capstyle="butt")
    def block(x,y,ww,hh,color):
        ax.add_patch(Rectangle((x,y),ww,hh,facecolor=color,edgecolor="none"))
    txt(5,8,"Plasma dispersion in ME/CFS differs by metabolic family",9.0,bold=True)
    line(5,15,w-5,15,teal,.95)
    x1,x2,x3=5,133,246
    line(128,19,128,114);line(241,19,241,114)
    txt(x1,23,"Metabolic dispersion",7.3,bold=True)
    txt(x1,33,f"BioMapAI · {cof['patients']} cases / {cof['controls']} controls",6.0)
    txt(x1,43,"RMS distance vs controls",6,col=muted)
    mid=80;scale=76
    line(mid,47,mid,73,"#8FA3AE",.65)
    for (label,value,col),y in zip([("Combined",total,muted),("Cofactors",float(cof["block_rms_ratio"]),ochre),("Energy",float(energy["block_rms_ratio"]),blue)],[50,60,70]):
        txt(x1,y,label,6.4)
        x=mid+(value-1)*scale
        block(min(mid,x),y-2.1,abs(x-mid),4.2,col)
        txt(124,y,f"{100*(value-1):+.1f}%".replace("-","−"),7.0,col,bold=True,align="right")
    txt(x1,80,"Zero = equal dispersion",5.9,col=muted)
    txt(x1,92,"Share of net energy RMS² decrease",6.05)
    txt(x1,101,"from succinate, fumarate and malate",6.05)
    txt(x1,110,f"{trio[0]:.1f}% (80% PCA) · {trio[1]:.1f}% (no PCA)",6.1,blue,bold=True)
    txt(x2,23,"Within-person persistence",7.1,bold=True)
    txt(x2,33,"Closer to own follow-up",5.95)
    txt(x2,43,"Same-group comparisons, %",6,col=muted)
    txt(206,53,"Cases",5.8,bold=True,align="right");txt(237,53,"Controls",5.8,bold=True,align="right")
    for label,source,where,y in [("Cofactors",follow,dict(context="QC957",representation="system/Cofactors and Vitamins"),63),("Energy",follow,dict(context="QC957",representation="system/Energy"),73),("Monocytes",cells,dict(context="Monocytes",representation="block80"),83)]:
        txt(x2,y,label,6.4)
        for x,g in [(206,"P"),(237,"C")]:
            value=100*float(one(source,group=g,**where)["own_vs_other"])
            txt(x,y,f"{value:.1f}",6.4,ink,bold=True,align="right")
    txt(x2,96,"BioMapAI · two visits (95 / 44)",5.9)
    txt(x2,105,"Vu · exercise interval (30 / 28)",5.9)
    txt(x3,23,"Aerobic capacity and cfRNA",7.25,bold=True)
    txt(x3,33,f"Gardella · {peakrows[0]['n']} cases with VO₂peak",6)
    txt(x3,43,"Adjusted rank correlation",6,col=muted)
    for lab,r,y in zip(["Global radius","Signed metabolic PC1","Unit metabolic PC1"],peakrows,[56,67,78]):
        txt(x3,y,lab,6.4);val=float(r["partial"]);txt(w-5,y,f"{val:+.3f}".replace("-","−"),6.6,teal,bold=True,align="right")
    txt(x3,92,"Exploratory axis. Reselecting it",6.0)
    txt(x3,101,"in each training set increased",6.0)
    txt(x3,110,"mean prediction error.",6.0)
    block(0,117,w,14,"#E8F3F1")
    txt(5,124,"Future test",6.5,teal,bold=True)
    txt(48,124,"Do exercise and recovery curves add information beyond peak uptake?",6.4)
    txt(5,136,"The RNA resources share 40 donors. Individual linkage to BioMapAI was unavailable.",6.0,col=muted)
    # Test text layout at the specified physical size (no cropping, stretching or rasterised labels).
    fig.canvas.draw(); renderer=fig.canvas.get_renderer()
    bounds=fig.bbox
    boxes=[]
    for t in texts:
        ext=t.get_window_extent(renderer)
        assert ext.x0>=0 and ext.y0>=0 and ext.x1<=bounds.x1 and ext.y1<=bounds.y1,t.get_text()
        for other,box in boxes:
            intersection=min(ext.x1,box.x1)-max(ext.x0,box.x0), min(ext.y1,box.y1)-max(ext.y0,box.y0)
            if min(intersection)>0.15:
                raise ValueError(f"Text overlap: {other} / {t.get_text()} ({intersection})")
        boxes.append((t.get_text(),ext))
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        options = {"metadata": {"Title": "Plasma dispersion in ME/CFS differs by metabolic family"}} if ext == "pdf" else {}
        fig.savefig(out / f"Graphical_Abstract.{ext}", dpi=600, facecolor="white", **options)
    plt.close(fig)


if __name__ == "__main__":
    import os
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--out", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1795996800")
    plt.rcParams["svg.hashsalt"] = "D138-v013-graphical-abstract"
    create(args.data, args.out)

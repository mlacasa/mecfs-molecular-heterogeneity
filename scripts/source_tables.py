"""Write the paper's four aggregate main tables and their captions."""
from pathlib import Path
import pandas as pd
import sys
D=Path(sys.argv[1])
OUT=D
def read(name): return pd.read_csv(D/(name+".csv"))
def save(n,df): df.to_csv(OUT/("source_"+n+".csv"),index=False)
a=read("familias_y_subfamilias").query("context=='QC957'").iloc[0]
p=read("persistence").query("context=='QC957' and representation=='system/Energy'").set_index("group")
c=read("geometria_RNA").query("representation=='block80'").set_index("context")
x=read("todas_modalidades").query("scope=='five_common'").groupby("group").n.first()
o=read("oxygen_current_bins").set_index("group")
rows=[("BioMapAI","Baseline plasma metabolites",a.patients,a.controls),("BioMapAI","Two metabolic visits",p.loc["P","paired"],p.loc["C","paired"]),("BioMapAI","Five baseline modalities",x["P"],x["C"]),("GSE293840","Baseline plasma cfRNA",c.loc["plasma","patients"],c.loc["plasma","controls"]),("GSE293840","Baseline cfRNA and day-one peak",o.loc["P","n"],o.loc["C","n"]),("GSE214283","Five PBMC populations, pre / 24 h",c.loc["B","patients"],c.loc["B","controls"])]
save("T1_populations",pd.DataFrame(rows,columns=["Resource","Analysis","ME/CFS","Controls"]))
sens=read("influence_both_groups");spec=read("spectrum");rows=[]
for ctx,system,desc in [("QC957","Cofactors and Vitamins","Cofactors and vitamins"),("QC957sub","Vitamin B6 Metabolism","Vitamin B6"),("QC957sub","Pantothenate and CoA Metabolism","Pantothenate and CoA"),("QC957sub","Nicotinate and Nicotinamide Metabolism","Nicotinate and nicotinamide"),("QC957","Energy","Energy"),("QC957sub","TCA Cycle","TCA cycle")]:
 sel=sens[(sens.context==ctx)&(sens.system==system)].set_index("group")
 sp=spec[(spec.context==ctx)&(spec.system==system)].iloc[0]
 rows.append([desc,int(sp.features),int(sp.components),sel.loc["P","ratio"],sel.loc["P","median_pair_ratio"],sel.ratio_min.min(),sel.ratio_max.max()])
save("T2_dispersion",pd.DataFrame(rows,columns=["Family or subfamily","Features","PCs","RMS ratio","Median ratio","Omission min","Omission max"]))
lo=read("seguimiento_celular")
rows=[]
for key,label in [("B","B cells"),("CD4T","CD4 T cells"),("CD8T","CD8 T cells"),("Monocytes","Monocytes"),("NK","Natural killer cells")]:
 s=lo[lo.context==key].set_index("group")
 rows.append([label,c.loc[key,"ratio"],100*s.loc["P","own_vs_other"],100*s.loc["C","own_vs_other"],s.loc["P","rotation_median"],s.loc["C","rotation_median"]])
save("T3_cell_populations",pd.DataFrame(rows,columns=["Population","RMS ratio","Own closer, ME/CFS (%)","Own closer, controls (%)","Rotation, ME/CFS (deg)","Rotation, controls (deg)"]))
cov=read("coverage").groupby(["test_site","group"])[["count","size"]].sum()
rows=[]
for site,label in [("ITH","Ithaca"),("LA","Los Angeles"),("NYC","New York City")]:
 rows.append([label,*cov.loc[(site,"P")].astype(int),*cov.loc[(site,"C")].astype(int)])
rows.append(["All sites",*cov.groupby("group").sum().loc["P"],*cov.groupby("group").sum().loc["C"]])
save("T4_peak_availability",pd.DataFrame(rows,columns=["Site","ME/CFS with peak","ME/CFS total","Controls with peak","Controls total"]))

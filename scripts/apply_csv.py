"""Apply the primary block analysis to new donor-level inputs, using an explicit mapping."""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from geometry import fit_blocks, dispersion, chemical_contributions, persistence

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline",help="CSV with donor in the first column, one numeric feature per remaining column")
    p.add_argument("blocks",help="CSV with feature and block columns")
    p.add_argument("groups",help="CSV with donor as index and group values P or C")
    p.add_argument("output",type=Path,help="New output directory")
    p.add_argument("--followup",help="Follow-up CSV with a subset of the baseline donors and the same features")
    args=p.parse_args()
    def features(path):
        table=pd.read_csv(path,index_col=0,dtype={0:str})
        if not table.index.is_unique:raise ValueError("Duplicate donors")
        return table
    x=features(args.baseline)
    group=features(args.groups).loc[x.index,"group"]
    if set(group)!={"P","C"}:raise ValueError("Expected two groups, P and C")
    mapping=pd.read_csv(args.blocks).set_index("feature")["block"]
    model=fit_blocks(x,mapping)
    follow=features(args.followup) if args.followup else None
    if follow is not None and (not follow.index.isin(x.index).all() or set(follow.columns)!=set(x.columns)):
        raise ValueError("Follow-up donors or features differ from the baseline design")
    rows=[];pieces=[]
    for block,fit in model.items():
        z=fit.project(x);pat=group.eq("P").to_numpy()
        dp,dc=dispersion(z[pat]),dispersion(z[~pat])
        row={"block":block,"components":len(fit.loadings),"patient_RMS":dp,"control_RMS":dc,"ratio":dp/dc if dc else np.nan}
        for name,value in chemical_contributions(fit,z[pat],z[~pat]).items():
            pieces.append((block,name,value))
        if follow is not None:
            f=pd.DataFrame(fit.project(follow),index=follow.index)
            for label in ["P","C"]:
                ids=f.index[group.loc[f.index].eq(label)]
                row["paired_"+label]=len(ids)
                row["own_closer_"+label]=persistence(pd.DataFrame(z,index=x.index).loc[ids],f.loc[ids]) if len(ids)>1 else np.nan
        rows.append(row)
    args.output.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(args.output/"systems.csv",index=False)
    pd.DataFrame(pieces,columns=["block","feature","delta_squared_RMS"]).to_csv(args.output/"attribution.csv",index=False)
if __name__=="__main__":main()

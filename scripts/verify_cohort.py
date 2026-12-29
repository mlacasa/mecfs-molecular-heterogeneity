"""Check primary geometry from source inputs in the archived staging layout."""
import argparse
from pathlib import Path
import sys
import tempfile
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
import os
AGGREGATES=Path(os.environ.get("D138_BASELINE_AGGREGATES", ROOT/"aggregates"))
sys.path.insert(0,str(ROOT))
from geometry import fit_blocks, dispersion, persistence, chemical_contributions

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort",choices=["xiong","gardella","vu"])
    parser.add_argument("staging",type=Path)
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT/"applications"/args.cohort))
    from data_d137 import data
    names={"xiong":"BioMapAI","gardella":"GSE293840","vu":"GSE214283"}
    with tempfile.TemporaryDirectory() as tmp:
        contexts,groups,_,_=data(names[args.cohort],args.staging,Path(tmp))
    bio=args.cohort=="xiong"
    expected=pd.read_csv(AGGREGATES/("familias_y_subfamilias.csv" if bio else "geometria_RNA.csv"))
    paired=pd.read_csv(AGGREGATES/("persistence.csv" if bio else "seguimiento_celular.csv"))
    chem=pd.read_csv(AGGREGATES/"metabolites_projected.csv")
    counts={"dispersion":0,"followup":0,"chemical_coordinates":0}
    with threadpool_limits(limits=1):
        for context,(x,y,labels) in contexts.items():
            if bio and context!="QC957":
                continue
            models=fit_blocks(x,labels)
            scores={k:m.project(x) for k,m in models.items()}
            scores["__combined__"]=np.column_stack(list(scores.values()))
            patient=groups.loc[x.index].to_numpy(bool)
            for name,z in scores.items():
                rep="block80" if name=="__combined__" else "system/"+name
                e=expected[(expected.context==context)&(expected.representation==rep)]
                if bio and name=="__combined__":
                    combined=pd.read_csv(AGGREGATES/"donor_resampling.csv")
                    e=combined[combined.system=="ALL"]
                if len(e)!=1:raise ValueError((context,rep))
                np.testing.assert_allclose(dispersion(z[patient])/dispersion(z[~patient]),e.ratio.item(),rtol=1e-9)
                counts["dispersion"]+=1
                if bio and name in {"Energy","Cofactors and Vitamins"}:
                    ac=chemical_contributions(models[name],z[patient],z[~patient])
                    ec=chem[chem.family==name].set_index("axis").loc[ac.index]
                    np.testing.assert_allclose(ac,ec.delta_pair_squared,atol=1e-9)
                    counts["chemical_coordinates"]+=len(ec)
                if y is None:continue
                for grp in ["P","C"]:
                    record=paired[(paired.context==context)&(paired.representation==rep)&(paired.group==grp)]
                    if record.empty:continue
                    matched=y.index[y.index.isin(x.index) & (groups.loc[y.index].to_numpy()==(grp=="P"))]
                    before=pd.DataFrame(z,index=x.index).loc[matched]
                    after=(np.column_stack([b.project(y.loc[matched]) for b in models.values()])
                           if name=="__combined__" else models[name].project(y.loc[matched]))
                    np.testing.assert_allclose(persistence(before,pd.DataFrame(after,index=matched)),record.own_vs_other.item(),atol=1e-10)
                    counts["followup"]+=1
    print(args.cohort,counts)
if __name__=="__main__":main()

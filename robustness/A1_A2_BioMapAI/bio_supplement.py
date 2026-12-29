"""Finalize all representation pairs, evaluability and English supplementary text."""
from bio_geometry import *
from bio_report import load_draws,FIG,TEAL,GREY
import matplotlib.pyplot as plt
from threadpoolctl import threadpool_info
import platform
import sys
from itertools import combinations
import importlib.metadata as im
data,systems,metrics=load_draws()
res=pd.read_csv(OUT/"A1_chemicals.csv")
paires=[]
for (ctx,fam),x in res.groupby(["context","system"]):
    for a,b in combinations(x.representation.unique(),2):
        z=x[x.representation==a].set_index("chemical").join(x[x.representation==b].set_index("chemical"),suffixes=("_a","_b"))
        for col in ("delta_abs","share_pct"):
            za=z[col+"_a"];zb=z[col+"_b"]
            # Quantise relative to magnitude at machine-scale ties: otherwise equal
            # squared loadings can acquire arbitrary rankings in two-variable PCAs.
            def stable(v):
                scale=max(1.,np.max(np.abs(v)));return (v/(1e-12*scale)).round()
            aa,bb=stable(za),stable(zb)
            rho=spearmanr(aa,bb).statistic if aa.nunique()>1 and bb.nunique()>1 else np.nan
            def top(k):
                if len(z)<k:return np.nan,np.nan
                ra=aa.rank(ascending=False,method="min");rb=bb.rank(ascending=False,method="min")
                # All tied entries at the boundary enter both sets. Report set sizes explicitly.
                sa=set(ra[ra<=k].index);sb=set(rb[rb<=k].index)
                return len(sa&sb),str(len(sa))+"/"+str(len(sb))
            t3,t3n=top(3);t5,t5n=top(5)
            paires.append([ctx,fam,a,b,col,rho,t3,t3n,t5,t5n,np.mean(np.sign(z.delta_signed_a)==np.sign(z.delta_signed_b))])
pd.DataFrame(paires,columns=["context","system","representation_a","representation_b","ranking","spearman_rho","top3_shared","top3_set_sizes","top5_shared","top5_set_sizes","fraction_same_delta_sign"]).to_csv(OUT/"A1_all_pairwise_rankings.csv",index=False)
qual=[];counts=[]
for j,s in enumerate(systems):
    for m,mode in enumerate(MODES):
        arr=data[1:,m,j,:]
        evaluable=np.isfinite(arr[:,0]) & (arr[:,1]>0); n=len(arr)
        rank=arr[:,3].astype(int); eligible=arr[:,4].astype(int);k=arr[:,2].astype(int)
        qual.append([s,mode,n,int(evaluable.sum()),n-evaluable.sum(),int((eligible<data[0,m,j,4]).sum()),int(eligible.min()),int(rank.min()),int((k!=data[0,m,j,2]).sum())])
        for val,num in zip(*np.unique(k,return_counts=True)):counts.append([s,mode,val,num])
pd.DataFrame(qual,columns=["system","mode","requested","valid_ratio","invalid_ratio","draws_with_lower_refit_eligibility","minimum_refit_eligible","minimum_refit_rank","draws_different_coordinate_count"]).to_csv(OUT/"A2_evaluability.csv",index=False)
pd.DataFrame(counts,columns=["system","mode","coordinates","draws"]).to_csv(OUT/"A2_dimension_frequencies.csv",index=False)

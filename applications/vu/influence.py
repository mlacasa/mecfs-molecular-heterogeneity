"""Fixed-projection case and control deletion, robust pair summaries and anchor checks."""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist
from threadpoolctl import threadpool_limits

def main(work):
    out=work/'results';geo=pd.read_csv(out/'geometry.csv.gz');profiles=pd.read_csv(out/'profiles.csv.gz')
    rr=[]
    for name,gdf in profiles.query("representation=='block80'").groupby('context'):
        p=out/name;z=np.load(p/'block80_scores.npz');ids=z['ids']
        g=gdf.set_index('donor').loc[ids].group.eq('P').values
        keys=json.loads((p/'axes_eigenvalues.json').read_text())
        for label,x in [('ALL',np.column_stack([z[k] for k,*_ in keys]))]+[(lab,z[k]) for k,lab,*_ in keys]:
            var=[x[sel].var(axis=0,ddof=1).sum() for sel in [g,~g]]
            if var[1]==0:continue
            primary=np.sqrt(var[0]/var[1]);rep='block80' if label=='ALL' else 'system/'+label
            assert np.isclose(primary,geo[(geo.context==name)&(geo.representation==rep)].ratio.item(),rtol=1e-7)
            d=[pdist(x[i]) for i in [g,~g]];man=[pdist(x[i],'cityblock').mean() for i in [g,~g]]
            for j,sel in enumerate([g,~g]):
                n=sel.sum();sq=((x[sel]-x[sel].mean(0))**2).sum(1);ss=sq.sum()
                newvar=np.maximum(0,(ss-n/(n-1)*sq)/(n-2))
                ratio=np.sqrt(newvar/var[1]) if j==0 else np.sqrt(np.divide(var[0],newvar,out=np.full_like(newvar,np.nan),where=newvar>1e-15))
                i=np.argmax(sq)
                rr.append([name,label,'P' if j==0 else 'C',ids[sel][i],n,sq[i]/ss if ss else np.nan,primary,ratio[i],np.nanmin(ratio) if np.isfinite(ratio).any() else np.nan,np.nanmax(ratio) if np.isfinite(ratio).any() else np.nan,np.median(d[0])/np.median(d[1]) if np.median(d[1]) else np.nan,man[0]/man[1] if man[1] else np.nan])
    pd.DataFrame(rr,columns='context system group most_influential n max_centered_SS_fraction ratio ratio_omit ratio_min ratio_max median_pair_ratio mean_L1_ratio'.split()).to_csv(out/'influence_both_groups.csv.gz',index=False)
    if json.loads((work/'run.json').read_text())['dataset']!='BioMapAI':return
    cs=pd.read_csv(next(work.parent.glob('*BioMapAI_geometric_source_audit_v001/results/clinical_individual_all_sources.csv.gz')))
    tests=[c for c in cs if c.startswith(('S1__RAND','S1__DANA','S1__NLT','S1__PSQI','S1__GSRS'))]
    rows=[]
    for (grp,t),m in cs.groupby(['study_ptorhc','timepoints']):
        for k in tests:
            ar=m[k].dropna()
            if len(ar):rows.append([grp,t,k,len(ar),ar.nunique(),ar.min(),ar.max(),(ar==0).mean(),(ar==1).mean(),ar.std(),ar.quantile(.75)-ar.quantile(.25)])
    pd.DataFrame(rows,columns='group visit scale n levels min max mass_0 mass_1 sd iqr'.split()).to_csv(out/'clinical_scales_by_visit.csv',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=1):main(Path(sys.argv[1]))

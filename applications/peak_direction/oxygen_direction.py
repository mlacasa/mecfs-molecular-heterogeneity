"""Describe peak oxygen uptake on fixed D137 axes. Run with INPUT_DIR OUTPUT_DIR."""
import os
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from scipy.spatial.distance import pdist

inp,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
def rank(x): return rankdata(x,method='average')
def corr(a,b):
    return np.corrcoef(a,b)[0,1] if min(np.std(a),np.std(b))>1e-12 else np.nan
def residual(a,d): return a-d@np.linalg.lstsq(d,a,rcond=None)[0]
def rho(a,b): return corr(rank(a),rank(b))
scores=np.load(inp/'block80_scores.npz',allow_pickle=False)
weights=np.load(inp/'loadings.npz',allow_pickle=False)
axes=json.loads((inp/'axes_eigenvalues.json').read_text())
ids=scores['ids'].astype(str)
def meta(f):
    t=pd.read_csv(inp/f,sep='\t').set_index('sample_id_0')
    assert t.index.is_unique and set(t.index)==set(ids)
    return t.loc[ids]
hist=meta('sample_metadata.tsv')
released=meta('Gardella_metadata_new.tsv')
prof=pd.read_csv(inp/'profiles.csv.gz').query("representation=='block80'").set_index('donor').loc[ids]
ctrl=(prof.group=='C').to_numpy()
assert (ctrl==(hist.phenotype=='HC').to_numpy()).all() and ctrl.sum()==75
assert hist.vo2peak1.notna().equals(released.vo2_peak_binned.notna())
coords=[];dictionary=[];blocks={};labels=[]
for key,domain,names,eigen in axes:
    w=weights[key]; anchor=np.abs(w).argmax(axis=1)
    orient=np.sign(w[np.arange(len(w)),anchor])
    values=scores[key]*orient
    values-=values[ctrl].mean(axis=0)
    blocks[domain]=values
    coords.append(values)
    for i,idx in enumerate(anchor):
        label=f'{domain} PC{i+1}';labels.append(label)
        for name,loading in zip(names,w[i]*orient[i]):
            dictionary.append(dict(axis=label,domain=domain,pathway=name,loading=loading,anchor=(name==names[idx]),variance_fraction=eigen[i]/sum(eigen)))
z=np.column_stack(coords)
radius=np.linalg.norm(z,axis=1)
err=np.max(abs(radius-prof.control_radius))
assert err<1e-7 and z.shape==(168,22) and min(radius)>0
blocks={'All blocks':z,**blocks}
features=[('radius',name,np.linalg.norm(x,axis=1)) for name,x in blocks.items()]
features += [('coordinate',name,z[:,i]) for i,name in enumerate(labels)]
features += [('unit direction',name,z[:,i]/radius) for i,name in enumerate(labels)]
records=[];pairs=[]
for release,meta,cols in [('continuous',hist,['vo2peak1','age','bmi']),('ordinal',released,['vo2_peak_binned','age_binned','bmi_binned'])]:
    m=meta[cols+['sex','test_site']].copy()
    m.columns=['peak','age','bmi','sex','site']
    for group in ('P','C'):
        for omitted in ['none',*sorted(m.site.unique())]:
            keep=(prof.group==group).to_numpy() & m.notna().all(axis=1).to_numpy()
            if omitted!='none':keep &= (m.site!=omitted).to_numpy()
            sub=m.iloc[np.where(keep)[0]]
            d=np.column_stack([np.ones(len(sub)),rank(sub.age),rank(sub.bmi),pd.get_dummies(sub[['sex','site']],drop_first=True,dtype=float).to_numpy()])
            y=rank(sub.peak);yr=residual(y,d)
            common=dict(release=release,group=group,omitted_site=omitted,n=len(sub))
            for kind,name,values in features:
                x=rank(values[keep])
                records.append(dict(**common,kind=kind,measure=name,rho=corr(y,x),partial=corr(yr,residual(x,d)),design_rank=np.linalg.matrix_rank(d)))
            dy=pdist(sub.peak.to_numpy()[:,None])
            for space,matrix in blocks.items():
                q=matrix[keep]
                for metric in ['Euclidean','angular']:
                    if metric=='Euclidean':dist=pdist(q)
                    else:
                        assert min(np.linalg.norm(q,axis=1))>0
                        dist=np.rad2deg(np.arccos(np.clip(1-pdist(q,metric='cosine'),-1,1)))
                    pairs.append(dict(**common,space=space,metric=metric,pairs=len(dist),rho=rho(dy,dist)))
for name,rows in [('peak_axes',records),('peak_distances',pairs),('axis_loadings',dictionary)]:
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
df=pd.DataFrame(records)
check=df.query("release=='continuous' and omitted_site=='none' and measure=='All blocks'").set_index('group')
reference_dir = Path(os.environ["D138_BASELINE_AGGREGATES"])
reference = pd.read_csv(reference_dir / "oxygen_by_radius.csv").query("representation=='block80' and sites=='all'").set_index("group")
for group, metric in [("P", "rho"), ("C", "partial")]:
    np.testing.assert_allclose(check.loc[group, metric], reference.loc[group, metric], atol=1e-5)

(out/'verification.json').write_text(json.dumps(dict(donors=len(ids),controls=int(ctrl.sum()),complete=check.n.to_dict(),axes=len(labels),radius_max_error=err,associations=len(records),pair_summaries=len(pairs)),indent=2))

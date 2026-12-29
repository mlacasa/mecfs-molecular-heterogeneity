"""D138 v003. Usage: python pc1_followup.py INPUT_DIR OUTPUT_DIR. Aggregate output only."""
from pathlib import Path
import os,sys,json
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from numpy.linalg import norm,svd,lstsq
from scipy import __version__ as scipy_version

inp,out=map(Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
scores=np.load(inp/'block80_scores.npz')
ids=scores['ids'].astype(str)
def linked(name):
    frame=pd.read_csv(inp/name,sep='\t').set_index('sample_id_0')
    assert frame.index.is_unique and set(ids)==set(frame.index)
    return frame.loc[ids]
hist=linked('sample_metadata.tsv');bands=linked('Gardella_metadata_new.tsv')
g=np.where(hist.phenotype=='HC','C','P');controls=g=='C'
axes=json.loads((inp/'axes_eigenvalues.json').read_text())
key,_,names,eigen=next(row for row in axes if row[1]=='metabolic')
original=pd.read_csv(inp/'primary_TMM.csv',index_col=0)
assert original.columns.is_unique and set(original.columns)==set(ids)
x=original.loc[names,ids].to_numpy().T
assert np.isfinite(x).all() and x.shape==(168,7)
z=(x-x.mean(axis=0))/x.std(axis=0,ddof=1)
w=np.load(inp/'loadings.npz')[key][0]
w=w*np.sign(w[np.argmax(abs(w))])
sc=(z-z[controls].mean(axis=0))@w
c=scores[key][:,0];c=c-c[controls].mean()
assert np.max(abs(sc-c))<1e-8
radius=norm(np.column_stack([scores[k]-scores[k][controls].mean(axis=0) for k,_,_,_ in axes]),axis=1)
unit=sc/radius
short=[n.replace('HALLMARK_','') for n in names]
features={s:z[:,i] for i,s in enumerate(short)}
features.update(global_radius=radius,metabolic_radius=norm(scores[key]-scores[key][controls].mean(axis=0),axis=1),signed_PC1=sc,unit_PC1=unit,equal_weights=z.mean(axis=1))
loadrows=[dict(pathway=k,loading=a,squared_loading=a*a) for k,a in zip(short,w)]
def alternative(mask,fit,style):
    xt=x[:,mask]
    scale=(np.subtract(*np.percentile(xt[fit],[75,25],axis=0))/1.349 if style=='IQR' else xt[fit].std(axis=0,ddof=1))
    assert min(scale)>0
    a=(xt-xt[fit].mean(axis=0))/scale
    _,_,v=svd(a[fit],full_matrices=False)
    vector=v[0]*np.sign(v[0]@w[mask]);return (a-a[controls].mean(axis=0))@vector
for name,style,fit in [('IQR_PC1','IQR',np.ones(len(g),bool)),('control_trained_PC1','SD',controls)]:
    features[name]=alternative(np.ones(7,bool),fit,style)
for i,name in enumerate(short):features['omit_pathway_'+name]=alternative(np.arange(7)!=i,np.ones(len(g),bool),'SD')
def correlations(matrix,frame):
    # Each column is ranked separately with average ranks. Residualize all on the same design.
    from scipy.stats import rankdata
    n=len(frame);xy=rankdata(np.column_stack([frame.peak,matrix]),axis=0)
    d=np.column_stack([np.ones(n),rankdata(frame.age),rankdata(frame.bmi),
                       pd.get_dummies(frame[['sex','site']],drop_first=True,dtype=float)])
    def coef(a):
        a=a-a.mean(axis=0);den=norm(a[:,0])*norm(a[:,1:],axis=0)
        return np.divide(a[:,0]@a[:,1:],den,out=np.full(len(den),np.nan),where=den>1e-9)
    dr=np.linalg.matrix_rank(d)
    return coef(xy),coef(xy-d@lstsq(d,xy,rcond=None)[0]) if n>dr+2 else np.full(matrix.shape[1],np.nan),dr
features_order=list(features);matrix=np.column_stack(list(features.values()))
rng=np.random.default_rng(138003);assoc=[];boot=[];plot=[]
for release,metadata,cols in [('continuous',hist,['vo2peak1','age','bmi']),('ordinal',bands,['vo2_peak_binned','age_binned','bmi_binned'])]:
    m=metadata[cols+['sex','test_site']].copy();m.columns=['peak','age','bmi','sex','site']
    for group in ['P','C']:
        idx=np.where((g==group)&m.notna().all(axis=1).to_numpy())[0]
        assert len(idx)==(63 if group=='P' else 56)
        cases={'all':idx}
        for site in sorted(m.site.unique()):cases['omit_'+site]=idx[(m.iloc[idx].site!=site).to_numpy()]
        for sex in sorted(m.sex.unique()):cases['sex_'+sex]=idx[(m.iloc[idx].sex==sex).to_numpy()]
        for subset,i in cases.items():
            raw,part,k=correlations(matrix[i],m.iloc[i])
            for name,a,b in zip(features_order,raw,part):assoc.append(dict(release=release,group=group,subset=subset,n=len(i),design_rank=k,measure=name,rho=a,partial=b))
        if release=='ordinal':
            tiers=pd.cut(m.iloc[idx].peak,[0,2,3,5],labels=['1–2','3','4–5'])
            for tier in tiers.cat.categories:
                j=idx[(tiers==tier).to_numpy()]
                if len(j):
                    lo,med,hi=np.quantile(unit[j],[.25,.5,.75]) if len(j)>=5 else [np.nan]*3
                    plot.append(dict(group=group,peak_band=tier,n=len(j),q25=lo,median=med,q75=hi))
            continue
        strata=[idx[v] for v in m.iloc[idx].groupby(['sex','site']).indices.values()]
        targets=short+['global_radius','signed_PC1','unit_PC1'];sel=[features_order.index(t) for t in targets]
        draws=[]
        for j in range(300):
            ix=np.concatenate([rng.choice(s,len(s),replace=True) for s in strata])
            draws.append(correlations(matrix[ix][:,sel],m.iloc[ix])[1])
        for t,arr in zip(targets,np.array(draws).T):
            good=arr[np.isfinite(arr)];q=np.quantile(good,[.05,.5,.95])
            boot.append(dict(group=group,measure=t,valid=len(good),p05=q[0],median=q[1],p95=q[2],fraction_negative=np.mean(good<0)))
for name,rows in [('pc1_associations',assoc),('pc1_bootstrap',boot),('pc1_loadings',loadrows),('pc1_peak_bands',plot)]:
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
a=pd.DataFrame(assoc).query("group=='P' and release=='continuous' and subset=='all'").set_index('measure')
reference_dir = Path(os.environ["D138_BASELINE_AGGREGATES"])
reference = pd.read_csv(reference_dir / "pc1_associations.csv")
reference = reference.query("group=='P' and release=='continuous' and subset=='all'").set_index("measure")
checked = ["global_radius", "signed_PC1", "unit_PC1"]
np.testing.assert_allclose(a.loc[checked, "partial"], reference.loc[checked, "partial"], atol=1e-6)
assert np.isclose(sum(w*w),1)
(out/'pc1_checks.json').write_text(json.dumps(dict(shape=list(x.shape),projection_error=float(np.max(abs(sc-c))),explained=eigen[0]/sum(eigen),associations=len(assoc),resamples_per_group=300,seed=138003,versions=dict(numpy=np.__version__,pandas=pd.__version__,scipy=scipy_version,python=sys.version.split()[0])),indent=2))

"""Decompose fixed, published D137 scores. No refit. See parameters and hashes."""
from pathlib import Path
import sys, json, hashlib
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
parent,work=map(Path,sys.argv[1:])
R=work/'results'
files=['QC957/axes_eigenvalues.json','QC957/loadings.npz','QC957/block80_scores.npz','profiles.csv.gz','geometry.csv.gz']
audit={}
hashes={x['path']:x['sha256'] for x in json.loads((parent/'publication_manifest.json').read_text(encoding='utf8'))['files']}
for f in files:
    source=parent/'results'/f
    h=hashlib.sha256(source.read_bytes()).hexdigest()
    assert h==hashes['results/'+f]
    dst=work/'inputs'/f
    dst.parent.mkdir(parents=True,exist_ok=True)
    dst.write_bytes(source.read_bytes())
    audit[f]=h
I=work/'inputs'
labels=pd.read_csv(I/'profiles.csv.gz').query("context=='QC957' and representation=='block80'").set_index('donor').group
scores=np.load(I/files[2]); loads=np.load(I/files[1]); groups=labels.loc[scores['ids']].to_numpy()
assert labels.index.is_unique and len(groups)==215 and sum(groups=='P')==136
geo=pd.read_csv(I/files[4]).query("context=='QC957'").set_index('representation')
pcs=[]; axes=[]; angles=[]; families={}; checks={}
for key,family,names,eigen in json.loads((I/files[0]).read_text()):
    if family not in ['Energy','Cofactors and Vitamins']:continue
    X=scores[key]; W=loads[key]; Z=X@W
    assert np.allclose(W@W.T,np.eye(len(W)))
    families[family]=X
    delta=lambda M: 2*(M[groups=='P'].var(axis=0,ddof=1)-M[groups=='C'].var(axis=0,ddof=1))
    pc=delta(X); axis=delta(Z)
    row=geo.loc['system/'+family]
    assert np.isclose(pc.sum(),row.PP_RMS**2-row.CC_RMS**2) and np.isclose(axis.sum(),pc.sum())
    checks[family]=dict(sum_delta_squared_RMS=float(pc.sum()),projected_sum=float(axis.sum()))
    for kind,M,ds,ids,out in [('PC',X,pc,range(1,len(pc)+1),pcs),('metabolite',Z,axis,names,axes)]:
        for i,(d,name) in enumerate(zip(ds,ids)):
            vp,vc=[M[groups==g,i].var(ddof=1) for g in ['P','C']]
            out.append(dict(family=family,axis=name,P_variance=vp,C_variance=vc,delta_pair_squared=2*(vp-vc),signed_fraction=d/pc.sum(),absolute_fraction=abs(d)/sum(abs(ds)),pc1_loading=W[0,i] if kind=='metabolite' else None))
    for origin,center in [('control',X[groups=='C'].mean(0)),('pooled',X.mean(0))]:
        for g in ['P','C']:
            Y=X[groups==g]-center; radius=np.linalg.norm(Y,axis=1)
            total=pdist(Y,'sqeuclidean'); radial=pdist(radius[:,None],'sqeuclidean'); angular=total-radial
            assert (angular>=-1e-10).all()
            angles.append(dict(family=family,origin=origin,group=g,n=len(Y),pairs=len(total),mean_sq=total.mean(),radial=radial.mean(),angular=angular.mean(),angular_fraction=angular.sum()/total.sum()))
from scipy.stats import spearmanr
comparisons=[]
for g in ['P','C']:
    x,y=[pdist(m[groups==g]) for m in families.values()]
    comparisons.append(dict(group=g,n=sum(groups==g),distinct_pairs=len(x),rho_energy_cofactor_distances=spearmanr(x,y).statistic))
for rows,name in [(pcs,'pc'),(axes,'metabolites_projected'),(angles,'radial_angular'),(comparisons,'between_family_pairs')]:
    pd.DataFrame(rows).to_csv(R/(name+'.csv'),index=False)
(R/'checks.json').write_text(json.dumps({'parent':parent.name,'verified_inputs':audit,'checks':checks},indent=2))

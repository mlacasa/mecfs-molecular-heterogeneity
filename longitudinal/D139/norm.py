from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,sys,zipfile,os
from scipy import stats
from scipy.spatial.distance import pdist,cdist
root=Path.cwd()
out=root/'results'
base=root.parents[1]
w=base/'D139'
a=base/'runs/20261129T153625178842Z_BioMapAI_systems_geometry_v001/results'
raw=base/'biomap_geometry_phase1_20261128'
chem=next(raw.glob('QC-norm Data Common wImp*.csv'))
clin=base/'runs/20261128T160258022577Z_BioMapAI_geometric_source_audit_v001/results/clinical_individual_all_sources.csv.gz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(f,o):f.write_text(json.dumps(o,indent=2,ensure_ascii=False,default=str),encoding='utf8')
def save(n,x):pd.DataFrame(x).to_csv(out/(n+'.csv'),index=False)
def record(paths):
 paths=list(paths)
 dump(out/'input_hashes.json',{p.relative_to(base).as_posix():sha(p) for p in paths})
 dump(root/'input_manifest.json',[dict(path=p.relative_to(base).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in paths])
 param=json.loads((root/'parameters.yaml').read_text())
 param.update(seed=1392026,protocol_sha=sha(root/'code_snapshot/05_analysis/D139/PROTOCOL.md'),script_sha=sha(Path(__file__)))
 dump(root/'parameters.yaml',param)
rng=np.random.default_rng(1392026)
times=['D1-PRE','D1-POST','D2-PRE','D2-POST']
families=['Energy','Cofactors and Vitamins']
tri=['succinate','fumarate','malate']

record([w/x for x in ['meta.csv','int.npz','map.csv']])
m=pd.read_csv(w/'meta.csv');f=pd.read_csv(w/'map.csv')
z=np.load(w/'int.npz')
X=z['X'];Y=z['Y']
i=m.t==times[0]
assert np.isfinite(Y).all() and (Y>0).all()
L=np.log2(Y)
s=L[i].std(0,ddof=1);iqr=np.subtract(*np.percentile(L[i],[75,25],axis=0))
assert (s>0).all()
Z=(L-L[i].mean(0))/s
assert np.max(abs(Z[i].mean(0)))<1e-10
f['baseline_sd']=s; f['baseline_iqr']=iqr
for g in m.g.unique():
 for t in times:
  f[g+'_'+t]=np.isnan(X[(m.g==g)&(m.t==t)]).mean(0)
f['baseline_missing']=np.isnan(X[i]).mean(0)
save('scale',f)
print(f.loc[(iqr==0)|(f.baseline_missing>.10),['Germain','baseline_missing','baseline_iqr','Bio']].to_string(index=False))
np.savez(w/'scale.npz',Z=Z,L=L,s=s,iqr=iqr,low=f.baseline_missing.to_numpy()<=.10)
dump(out/'norm.json',dict(log=2,baseline=len(Z[i]),standardized_finite=bool(np.isfinite(Z).all()),min_sd=float(s.min()),zero_iqr=f.Germain[iqr==0].tolist(),common=int(f.Bio.notna().sum())))


from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,sys,zipfile,os
from scipy import stats
from scipy.spatial.distance import pdist,cdist,squareform
root=Path.cwd()
out=root/'results'
base=root.parents[1]
w=base/'D139'
a=base/'runs/20261129T153625178842Z_BioMapAI_systems_geometry_v001/results'
raw=base/'biomap_geometry_phase1_20261128'
clin=base/'runs/20261128T160258022577Z_BioMapAI_geometric_source_audit_v001/results/clinical_individual_all_sources.csv.gz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(f,o):f.write_text(json.dumps(o,indent=2,ensure_ascii=False,default=str),encoding='utf8')
def save(n,x):pd.DataFrame(x).to_csv(out/(n+'.csv'),index=False)
def record(paths):
 paths=list(paths)+[prior,ref]
 hashes={p.relative_to(base).as_posix():sha(p) for p in paths}
 old=json.loads(prior.read_text())
 for p in paths[:-2]:
  key=p.relative_to(base).as_posix()
  assert old[key]==hashes[key],key
 dump(out/'input_hashes.json',hashes)
 dump(root/'input_manifest.json',[dict(path=p.relative_to(base).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in paths])
 param=json.loads((root/'parameters.yaml').read_text())
 param.update(seed=1402026,protocol_sha=sha(root/'code_snapshot/05_analysis/D140/PROTOCOL.md'),script_sha=sha(Path(__file__)))
 dump(root/'parameters.yaml',param)
families=['Energy','Cofactors and Vitamins']
times=['D1-PRE','D1-POST','D2-PRE','D2-POST']
def band(x):
 assert np.isfinite(x).all()
 return np.percentile(x,[2.5,97.5])
def perm(n,N,stream):
 return np.random.default_rng(1402026+stream).permuted(np.tile(np.arange(n,dtype=np.int32),(N,1)),axis=1)
prior=base/'runs/20261229T103042325567Z_Germain2022_D139_ger_v001/results/input_hashes.json'
ref=prior.with_name('posthoc_self.csv')
record([w/x for x in ['meta.csv','scale.npz','map.csv']])
m=pd.read_csv(w/'meta.csv');fmap=pd.read_csv(w/'map.csv');u=np.load(w/'scale.npz')
M=m[m.t==times[0]].reset_index(drop=True)
ids=M.id.to_numpy();p=M.g.eq('CFS').to_numpy()
idx=m.reset_index().pivot(index='id',columns='t',values='index').loc[ids,times]
complete=idx.notna().all(axis=1).to_numpy()
assert idx.iloc[:,[0,2]].notna().all().all() and (complete.sum(),p[complete].sum())==(97,55)
z=u['Z'][idx[complete].to_numpy(int)]
s42=pd.read_csv(ref).query("mode=='common'").set_index(['group','family'])
def unit(x):
 length=np.linalg.norm(x,axis=1)
 assert np.all(length>1e-10)
 return x/length[:,None]
rows=[];results=[]
for j,g in enumerate(['P','C']):
 mask=p[complete]==(g=='P')
 n=mask.sum();ii=np.arange(n)
 weights=np.random.default_rng(1402026+j).multinomial(n,[1/n]*n,9999)
 den=n*n-(weights**2).sum(1)
 order=perm(n,9999,2+j)
 gaps=[];est=[]
 for f in families:
  x=z[mask][:,:,(fmap.family.eq(f)&fmap.Bio.notna()).to_numpy()]
  assert x.shape==(n,4,9 if f=='Energy' else 30)
  U=unit(x[:,1]-x[:,0]);V=unit(x[:,3]-x[:,2])
  D=U@V.T;off=~np.eye(n,dtype=bool);diag=np.diag(D)
  own=diag.mean();other=D[off].mean();gap=own-other
  assert abs(s42.loc[(g,f),'gap']-gap)<1e-12
  boots=weights@diag/n-((weights@(D*off))*weights).sum(1)/den
  est.append(gap);gaps.append(boots)
  null_own=D[ii,order].mean(1)
  null=(n*n*null_own-D.sum())/(n*(n-1))
  assert np.allclose(null,(null_own-D.mean())*n/(n-1))
  for k in range(3):
   E=D[:,order[k]]
   assert np.isclose(null[k],np.diag(E).mean()-E[off].mean())
  count=int((null>=gap-1e-14).sum())
  rows.append(dict(group=g,family=f,n=n,mean_self=own,mean_other=other,gap=gap,exceed=count,p=(count+1)/10000))
 lo,hi=band(gaps[1]-gaps[0])
 results.append(dict(group=g,n=n,cof_minus_energy=est[1]-est[0],lo=lo,hi=hi))
res=pd.DataFrame(rows);res['q4']=stats.false_discovery_control(res.p)
print(res.to_string(index=False),results)
save('identity',res);save('paired',results)
dump(out/'checks.json',dict(S42=True,complete=97,bootstrap=9999,perm=9999,paired=True))


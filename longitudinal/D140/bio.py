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
prior=base/'runs/20261229T103209487767Z_BioMapAI_D139_bio_v001/results/input_hashes.json'
ref=prior.with_name('neighbors.csv')
chem=next(raw.glob('QC-norm Data Common wImp*.csv'))
q='QC957';i='Immune'
files=[a/k/j for k in [q,i] for j in ['block80_scores.npz','block80_followup.npz','axes_eigenvalues.json']]
record(files+[chem,clin,raw/'omics.zip'])
T=pd.read_csv(clin)
meta=T[T.timepoints.eq('tp1')].set_index('sample_id_tp1')
assert meta.index.is_unique
M={};V={};dct={}
for k in (q,i):
 dct[k]=json.loads((a/k/'axes_eigenvalues.json').read_text())
 for t,tag in enumerate(['scores','followup']):
  tdata=np.load(a/k/('block80_'+tag+'.npz'))
  idx=pd.Index(tdata['ids']);assert idx.is_unique
  for key,f,names,_ in dct[k]:
   M[k,t,f]=pd.DataFrame(tdata[key],index=idx)
  M[k,t,'Combined']=pd.concat([M[k,t,b[1]] for b in dct[k]],axis=1,ignore_index=True)
 V[k]=M[k,0,'Combined'].index
def pat(ix):return meta.loc[ix].study_ptorhc.eq('MECFS').to_numpy()
def zscale(x):return (x-x.mean())/x.std(ddof=1)
Q=pd.read_csv(chem).set_index('CHEMICAL_NAME')
def raw_frame(df,ix):return df.loc[:,meta.loc[ix].visit_key].T.set_axis(ix)
X=np.log2(raw_frame(Q.loc[[n for _,_,ns,_ in dct[q] for n in ns]],V[q]).astype(float))
Z=zscale(X);p=pat(V[q]);assert p.sum()==136 and len(p)==215
imm=raw_frame(pd.read_csv(zipfile.ZipFile(raw/'omics.zip').open('Omics_Dataset/Immune.csv'),index_col=0),V[i])
un={'Combined':Z,'Immune':zscale(imm.loc[:,[n for _,_,ns,_ in dct[i] for n in ns]])}
def adj(x,k):
 d=cdist(x,x);np.fill_diagonal(d,np.inf);u=np.partition(d,k-1,axis=1)[:,[k-1]]
 W=(d<u)+((k-(d<u).sum(1,keepdims=True))/(d==u).sum(1,keepdims=True))*(d==u)
 assert np.allclose(W.sum(1),k)
 return W

for f in families:un[f]=Z[next(j[2] for j in dct[q] if j[1]==f)]
both=V[q].intersection(V[i])
twice=both.intersection(M[q,1,'Combined'].index).intersection(M[i,1,'Combined'].index)
assert (len(both),pat(both).sum(),len(twice),pat(twice).sum())==(210,133,136,93)
assert meta.loc[both].study_ptorhc.nunique()==2
assert all(np.isfinite(x).all().all() for x in [*M.values(),*un.values()])
S44=pd.read_csv(ref)
def recheck(X,Y,k,P):
 n=len(X)
 A=adj(X,k);B=adj(Y,k)
 observed=(A*B).sum()/(n*k)
 ii,jj=np.nonzero(A);val=A[ii,jj]
 binary=np.all(val==1) and np.all((B==0)|(B==1))
 if binary:B=B.astype('uint8')
 null=np.empty(len(P))
 for l in range(0,len(P),1024):
  order=P[l:l+1024]
  u=B[order[:,ii],order[:,jj]]
  null[l:l+len(order)]=(u.sum(1,dtype=np.int32) if binary else (u*val).sum(1))/(n*k)
 for j in range(3):assert np.isclose(null[j],(A*B[np.ix_(P[j],P[j])]).sum()/(n*k))
 lo,hi=band(null)
 count=int((null>=observed-1e-14).sum())
 return dict(n=n,k=k,overlap=observed,uniform=k/(n-1),lo_null=lo,hi_null=hi,exceed=count,p_upper=(1+count)/(len(P)+1))
rows=[]
for j,g in enumerate(['P','C']):
 for idx,sets,offset in [(both,[('baseline','block80',0),('baseline','original',0)],0),(twice,[('paired1','block80',0),('paired2','block80',1)],2)]:
  ids=idx[pat(idx)==(g=='P')]
  perms=perm(len(ids),99999,10+j+offset)
  for scope,mode,t in sets:
   Y=(M[i,t,'Combined'] if mode=='block80' else un[i]).loc[ids].to_numpy()
   for f in families+['Combined']:
    X=(M[q,t,f] if mode=='block80' else un[f]).loc[ids].to_numpy()
    for k in (3,5,10):
     rows.append(dict(group=g,scope=scope,mode=mode,family=f,**recheck(X,Y,k,perms)))
   print('Precision',g,scope,mode,len(rows),flush=True)
tbl=pd.DataFrame(rows)
cols=['group','scope','mode','family','k']
assert len(tbl)==72
for col in ['overlap','uniform','n']:
 assert np.allclose(tbl.set_index(cols)[col].sort_index(),S44.set_index(cols)[col].sort_index(),atol=1e-13,rtol=0)
tbl['q_all']=stats.false_discovery_control(tbl.p_upper)
save('neighbors',tbl)
print(tbl.sort_values('p_upper').head(9).to_string(index=False),flush=True)
# Fixed-coordinate donor displacements. Correlate lengths or distances within each space.
def stdrank(X):
 r=stats.rankdata(X,axis=-1);r-=r.mean(axis=-1,keepdims=True)
 return r/np.linalg.norm(r,axis=-1,keepdims=True)
def sr(X,Y):return (stdrank(X)*stdrank(Y)).sum(axis=-1)
def test(x,y,P,pattern=False):
 a=stdrank(x);b=stdrank(y);obs=a@b
 assert abs(obs-stats.spearmanr(x,y).statistic)<1e-12
 if pattern:
  mat=squareform(b);I,J=np.triu_indices(P.shape[1],1)
 count=0
 for l in range(0,len(P),128):
  order=P[l:l+128]
  null=(mat[order[:,I],order[:,J]] if pattern else b[order])@a
  count+=int((np.abs(null)>=abs(obs)-1e-14).sum())
 return dict(rho=obs,exceed=count,p=(1+count)/(1+len(P)))
outcome=[];secondary=[];boots=[];point=[]
for j,g in enumerate(['P','C']):
 ids=twice[pat(twice)==(g=='P')];n=len(ids)
 def delta(k,f='Combined'):return M[k,1,f].loc[ids].values-M[k,0,f].loc[ids].values
 X=delta(q);Y=delta(i)
 assert X.shape==(n,207) and Y.shape==(n,91)
 x=np.linalg.norm(X,axis=1);y=np.linalg.norm(Y,axis=1)
 P=perm(n,9999,20+j)
 stat=test(x,y,P)
 bt=np.random.default_rng(1402026+30+j).integers(n,size=(9999,n))
 boot=sr(x[bt],y[bt]);boots.append(boot);point.append(stat['rho'])
 lo,hi=band(boot)
 loo=[sr(np.delete(x,h),np.delete(y,h)) for h in range(n)]
 outcome.append(dict(group=g,n=n,metric='length',**stat,lo=lo,hi=hi,loo_min=min(loo),loo_max=max(loo)))
 outcome.append(dict(group=g,n=n,metric='pattern',**test(pdist(X),pdist(Y),P,True)))
 for f in families:secondary.append(dict(group=g,n=n,family=f,rho=sr(np.linalg.norm(delta(q,f),axis=1),y)))
lo,hi=band(boots[0]-boots[1])
change=pd.DataFrame(outcome);change['q4']=stats.false_discovery_control(change.p)
contrast=dict(rho_P_minus_C=point[0]-point[1],lo=lo,hi=hi)
save('change',change);save('contrast',[contrast]);save('secondary',secondary)
print(change.to_string(index=False),contrast,secondary,flush=True)
dump(out/'checks.json',dict(S44=True,n=136,p=93,c=43,perm_neighbors=99999,perm_change=9999,bootstrap=9999))


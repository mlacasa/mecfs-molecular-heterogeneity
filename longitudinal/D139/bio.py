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

norm=np.linalg.norm
def pca(x):
 _,s,v=np.linalg.svd(x,full_matrices=False)
 v*=np.sign(v[np.arange(len(v)),np.argmax(abs(v),axis=1)])[:,None]
 return v[:1+np.searchsorted(np.cumsum(s*s),.8*(s@s))].T
def var(x):return np.var(x,axis=-2,ddof=1).sum(-1)
def ratio(x,p):return np.sqrt(var(x[p])/var(x[~p]))
def quant(x):return np.nanpercentile(x,[2.5,97.5])
def draws(p):
 return [rng.choice(i,(999,len(i))) for i in [np.flatnonzero(p),np.flatnonzero(~p)]]
rs=[];chemres=[]
def report(f,mode,sample,t,x,p,boot=None,b0=None):
 r=ratio(x,p)
 loo=[ratio(np.delete(x,j,0),np.delete(p,j)) for j in range(len(x))]
 z=dict(family=f,mode=mode,sample=sample,time=t,P=p.sum(),C=(~p).sum(),dim=x.shape[1],R=r,omit_min=min(loo),omit_max=max(loo),median_ratio=np.median(pdist(x[p]))/np.median(pdist(x[~p])))
 b=None
 if boot is not None:
  b=np.sqrt(var(x[boot[0]])/var(x[boot[1]]))
  z['lo'],z['hi']=quant(b)
  if b0 is not None:
   z['rel']=r/b0[0];z['rel_lo'],z['rel_hi']=quant(b/b0[1])
 rs.append(z)
 return r,b
def attribution(f,t,x,p,names):
 delta=2*(x[p].var(0,ddof=1)-x[~p].var(0,ddof=1))
 assert np.isclose(delta.sum(),np.mean(pdist(x[p])**2)-np.mean(pdist(x[~p])**2))
 for n,d in zip(names,delta):
  chemres.append(dict(family=f,time=t,name=n,delta=d,total=delta.sum(),fraction=d/delta.sum(),R=ratio(x[:,[list(names).index(n)]],p),trio=n.lower() in tri))
def corr(x,y):return stats.spearmanr(x,y).statistic
def proximity(x,y):
 d=cdist(x,y);q=d.diagonal()[:,None];wins=((q<d)+.5*(q==d))
 return (wins.sum()-.5*len(x))/(len(x)*(len(x)-1))

q='QC957';i='Immune'
files=[a/k/j for k in [q,i] for j in ['block80_scores.npz','block80_followup.npz','axes_eigenvalues.json']]
record(files+[a/'cross_systems.csv.gz',a/'cross_modal.csv.gz',chem,clin,w/'map.csv',raw/'omics.zip'])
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
assert np.isfinite(un['Immune']).all().all() and np.isfinite(Z).all().all()
fmap=pd.read_csv(w/'map.csv')
duration=[];paired=[];B6=['pyridoxal','pyridoxate']
for f in families:
 ix=fmap.loc[(fmap.family==f)&fmap.Bio.notna(),'Bio'].tolist()
 names=next(j[2] for j in dct[q] if j[1]==f)
 un[f]=Z[names]
 x=Z[ix].values;rob=X[ix].values
 panels={'common':x,'common80':x@pca(x),'complete_family':un[f].values,'family80':M[q,0,f].values,'IQR':(rob-np.median(rob,0))/np.subtract(*np.percentile(rob,[75,25],axis=0))}
 if f==families[1]:
  y=Z[B6].values
  panels.update(B6=y,B6_80=y@pca(y),without_B6=Z[[j for j in names if j not in B6]].values)
 for mode,y in panels.items():
  assert np.isfinite(y).all()
  report(f,mode,'all','tp1',y,p,draws(p) if mode=='common' else None)
  cat=meta.loc[V[q]].illness_duration.to_numpy()
  within=0
  for label in ('Short','Long'):
   jj=cat==label
   within+=(jj.sum()-1)*var(y[jj])
   duration.append(dict(family=f,mode=mode,stratum=label,n=jj.sum(),controls=(~p).sum(),R=np.sqrt(var(y[jj])/var(y[~p]))))
  duration.append(dict(family=f,mode=mode,stratum='pooled_within',n=p.sum(),controls=(~p).sum(),R=np.sqrt(within/(p.sum()-2)/var(y[~p])),between_fraction=1-within/((p.sum()-1)*var(y[p]))))
 attribution(f,'tp1',x,p,ix)
 ids=V[q].intersection(M[q,1,f].index);pt=pat(ids)
 assert len(ids)==139 and pt.sum()==95
 bt=draws(pt);b0=None
 for t in (0,1):
  y=M[q,t,f].loc[ids].values
  b0=report(f,'paired80','paired','tp'+str(t+1),y,pt,bt,b0)
 for g,r in [('P',pt),('C',~pt)]:
  paired.append(dict(family=f,group=g,n=r.sum(),proximity=proximity(*[M[q,t,f].loc[ids[r]].values for t in (0,1)])))
R=pd.DataFrame(rs);print(R[['family','mode','R','lo','hi']].round(4).to_string(index=False),flush=True)
assert np.allclose(R.query("mode=='family80'").R,[.730,1.233],atol=.0005)
save('dispersion',R);save('chemistry',chemres);save('duration',duration);save('persistence',paired)
def radius(k,t,f,ids):
 center=M[k,0,f].loc[~pat(V[k])].mean(axis=0)
 return norm(M[k,t,f].loc[ids].values-center.values,axis=1)
both=V[q].intersection(V[i])
twice=both.intersection(M[q,1,'Combined'].index).intersection(M[i,1,'Combined'].index)
source=pd.read_csv(a/'cross_systems.csv.gz')
sub=source[(source.a==q)&(source.system_a.isin(['system/'+f for f in families]))]
save('quest',sub[(sub.b=='Quest')&(sub.system_b=='system/Inflammation')])
h=sub[sub.b==i].copy()
assert len(h)==192
def recalc(row):
 idx=twice[pat(twice)==(row.group=='P')]
 assert len(idx)==row.n
 t=int(row.visit=='followup_radius')
 return stats.spearmanr(radius(q,t,row.system_a[7:],idx),radius(i,t,row.system_b[7:],idx))
h[['rho_check','p_approx']]=np.array([recalc(row) for row in h.itertuples()])
err=max(abs(h.rho-h.rho_check));print('err',err,flush=True);assert err<1e-10
h['q192']=stats.false_discovery_control(h.p_approx)
h['same_direction']=h.groupby(['group','system_a','system_b']).rho.transform(lambda x:x.prod()>0)
save('immune192',h)
def adj(x,k):
 d=cdist(x,x);np.fill_diagonal(d,np.inf);u=np.partition(d,k-1,axis=1)[:,[k-1]]
 W=(d<u)+((k-(d<u).sum(1,keepdims=True))/(d==u).sum(1,keepdims=True))*(d==u)
 assert np.allclose(W.sum(1),k)
 return W
def overlap(x,y,k,perm=0):
 A=adj(x,k);B=adj(y,k);n=len(A)
 ii,jj=np.nonzero(A);val=A[ii,jj];obs=(A*B).sum()/(n*k)
 if perm==0:return obs
 r=np.array([rng.permutation(n) for _ in range(perm)])
 null=(B[r[:,ii],r[:,jj]]*val).sum(1)/(n*k)
 l,u=quant(null)
 return dict(n=n,k=k,overlap=obs,uniform=k/(n-1),lo_null=l,hi_null=u,p_upper=(1+(null>=obs-1e-14).sum())/(perm+1))
neighbors=[];equal=[]
for scope,ix,t in [('baseline',both,0),('paired1',twice,0),('paired2',twice,1)]:
 for mode in (['block80','original'] if scope=='baseline' else ['block80']):
  for g in ['P','C']:
   ids=ix[pat(ix)==(g=='P')]
   y=(M[i,t,'Combined'] if mode=='block80' else un[i]).loc[ids].values
   for f in families+['Combined']:
    x=(M[q,t,f] if mode=='block80' else un[f]).loc[ids].values
    for k in [3,5,10]:
     s=overlap(x,y,k,999)
     neighbors.append(dict(group=g,scope=scope,mode=mode,family=f,**s))
     if mode=='block80' and scope=='baseline':
      sz=min(pat(both).sum(),(~pat(both)).sum())
      for rep in range(100):
       jj=rng.choice(len(ids),sz,replace=False)
       equal.append(dict(group=g,k=k,family=f,n=sz,rep=rep,overlap=overlap(x[jj],y[jj],k)))
N=pd.DataFrame(neighbors);N['q_all']=stats.false_discovery_control(N.p_upper)
r=N.query("scope=='baseline' and mode=='block80' and k==5")
print(r.round(4).to_string(index=False))
s=pd.read_csv(a/'cross_modal.csv.gz').query("scope=='pairwise' and a=='QC957' and b=='Immune'").set_index('group')
assert np.allclose(r.query("family=='Combined'").set_index('group').overlap.sort_index(),s.top5.sort_index())
save('neighbors',N);save('equal_n',equal)
dump(out/'checks.json',dict(immune_error=err,immune_tests=len(h),n_paired=len(twice),n_cross=len(both),neighbors=len(N),perm=999,proximity=paired))

# Post hoc explanation of the time variation of the paired ratio.
check=[]
tp2=T[T.timepoints.eq('tp2')].set_index('sample_id_tp1')
assert tp2.index.is_unique
for f in families:
 ns=un[f].columns
 ids=V[q].intersection(M[q,1,f].index);pt=pat(ids)
 xt=np.log2(Q.loc[ns,tp2.loc[ids].visit_key].T.astype(float)).set_axis(ids)
 xt=(xt-X[ns].mean())/X[ns].std(ddof=1)
 for mode,(x,y) in {'block80':[M[q,t,f].loc[ids].values for t in (0,1)],'original':[Z.loc[ids,ns].values,xt.values]}.items():
  assert np.isfinite(y).all()
  for g,idx in [('P',pt),('C',~pt)]:
   r1=np.sqrt(2*var(x[idx]));r2=np.sqrt(2*var(y[idx]))
   check.append(dict(family=f,mode=mode,group=g,n=idx.sum(),rms1=r1,rms2=r2,within_ratio=r2/r1,R1=ratio(x,pt),R2=ratio(y,pt),med1=np.median(pdist(x[idx])),med2=np.median(pdist(y[idx]))))
  if mode=='original':
   proj=pca(Z[ns].values)
   for t,xx in enumerate([x,y]):
    assert np.allclose(pdist(xx@proj),pdist(M[q,t,f].loc[ids].values))
save('posthoc_temporal',check)
print(pd.DataFrame(check).round(3).to_string(index=False))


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

record([w/x for x in ['meta.csv','scale.npz','map.csv']])
m=pd.read_csv(w/'meta.csv');fmap=pd.read_csv(w/'map.csv');u=np.load(w/'scale.npz')
M=m[m.t==times[0]].reset_index(drop=True)
ids=M.id.to_numpy();p=M.g.eq('CFS').to_numpy()
index=m.reset_index().pivot(index='id',columns='t',values='index').loc[ids,times]
complete=index.notna().all(axis=1).to_numpy()
assert index.iloc[:,[0,2]].notna().all().all() and (complete.sum(),p[complete].sum())==(97,55)
z=u['Z'][index.fillna(0).to_numpy(int)];z[index.isna().to_numpy()]=np.nan
# Post hoc after initial D139 estimates. Separate stream leaves all protocol draws unchanged.
extra=[];erng=np.random.default_rng(1392027)
V={};tra=[];bells=[];near=[];within=[];loads=[]
def unit(x):
 n=norm(x,axis=1)
 return x/np.where(n>1e-10,n,np.nan)[:,None]
def cos(x,y):return np.clip((unit(x)*unit(y)).sum(1),-1,1)
def angle(c):return np.degrees(np.arccos(c))
def bell(z,idx,name):
 r=M.loc[idx];v=r.bell.to_numpy();b=stats.spearmanr(v,z)
 d=pd.get_dummies(r[['sex','age','bmi']].astype(str),drop_first=True,dtype=float)
 design=np.column_stack([np.ones(len(r)),d])
 a=stats.rankdata(np.c_[v,z],axis=0)
 e=a-design@np.linalg.lstsq(design,a,rcond=None)[0]
 bells.append(dict(family=f,group='P' if p[idx].all() else 'C',measure=name,n=len(r),rho=b.statistic,p=b.pvalue,partial=np.corrcoef(e.T)[0,1]))
def geometry(x,sel,mode):
 for g,k in [('P',p),('C',~p)]:
  idx=k&sel
  h=x[idx];a,b,c,d=h.transpose(1,0,2)
  pairs={'day1':b-a,'day2':d-c,'recovery':c-b,'residual':c-a}
  if mode=='common':
   bell(norm(x[k,0]-x[~p,0].mean(0),axis=1),k,'baseline_radius')
   bell(x[k,0]@V[f][:,0],k,'baseline_PC1')
  for name,y in pairs.items():
   mag=norm(y,axis=1)
   if mode=='common':
    bell(mag,idx,name+'_length');bell(unit(y)@V[f][:,0],idx,name+'_uPC1')
   for trim in [0,.10]:
    ii=(mag>1e-10)&(mag>=np.quantile(mag,trim))
    Y=y[ii];U=unit(Y);co=np.clip(1-pdist(U,'cosine'),-1,1)
    boots=rng.integers(len(Y),size=(999,len(Y)))
    lo,hi=quant(1-norm(U[boots].mean(1),axis=1))
    tra.append(dict(family=f,mode=mode,group=g,contrast=name,trim=trim,n=len(Y),median_length=np.median(mag[ii]),rms_between=np.sqrt(2*var(Y)),median_cos=np.median(co),median_angle=np.median(angle(co)),cancel=1-norm(U.mean(0)),lo=lo,hi=hi,cancel_weighted=1-norm(Y.sum(0))/norm(Y,axis=1).sum()))
  U=unit(b-a);W=unit(d-c);n=len(U);assert np.isfinite(U+W).all()
  D=U@W.T;off=~np.eye(n,dtype=bool);diag=np.diag(D)
  weights=erng.multinomial(n,[1/n]*n,999)
  den=n*n-(weights**2).sum(1)
  gap=weights@diag/n-((weights@(D*off))*weights).sum(1)/den
  lo,hi=quant(gap)
  extra.append(dict(family=f,mode=mode,group=g,n=n,mean_self=diag.mean(),mean_other=D[off].mean(),gap=diag.mean()-D[off].mean(),lo=lo,hi=hi,win=((diag[:,None]>D)+.5*(diag[:,None]==D))[off].mean()))
  for name,y1,y2 in [('repeat',b-a,d-c),('reversal',a-b,c-b)]:
   co=cos(y1,y2)
   if mode=='common':bell(co,idx,name+'_cos')
   for trim in [0,.1]:
    ok=np.isfinite(co)
    for yy in (y1,y2):ok&=norm(yy,axis=1)>=np.quantile(norm(yy,axis=1),trim)
    v=co[ok];lo,hi=quant(np.median(rng.choice(v,(999,len(v))),axis=1))
    within.append(dict(family=f,mode=mode,group=g,metric=name,trim=trim,n=len(v),median_cos=np.median(v),lo=lo,hi=hi,positive=(v>0).mean(),median_angle=np.median(angle(v))))
 for t in (1,2,3):
  for g,k in [('P',p),('C',~p)]:
   for label,idx in [('complete',k&sel)]+([('paired',k)] if t==2 else []):
    xx=x[idx,0];yy=x[idx,t];d=cdist(xx,yy);n=len(xx)
    Q=(d.diagonal()[:,None]<d)+.5*(d.diagonal()[:,None]==d);np.fill_diagonal(Q,0)
    weights=rng.multinomial(n,[1/n]*n,999)
    lo,hi=quant(((weights@Q)*weights).sum(1)/(n*n-(weights**2).sum(1)))
    near.append(dict(family=f,mode=mode,group=g,sample=label,time=times[t],n=n,own=np.median(d.diagonal()),other=np.median(d[~np.eye(n,dtype=bool)]),proximity=proximity(xx,yy),lo=lo,hi=hi))
for f in families:
 ix=(fmap.family.eq(f)&fmap.Bio.notna()).to_numpy()
 V[f]=pca(z[:,0,ix])
 for n,l in zip(fmap.Germain[ix],V[f][:,0]):loads.append(dict(family=f,analyte=n,loading=l))
equal=min(x.shape[1] for x in V.values())
for f in families:
 full=fmap.family.eq(f).to_numpy(); ix=full&fmap.Bio.notna().to_numpy();low=ix&u['low']
 x=z[:,:,ix];allx=z[:,:,full];val=u['L'][index.fillna(0).to_numpy(int)][:,:,ix]
 robust=(val-np.median(val[:,0],0))/u['iqr'][ix]
 panels={'common':x,'common80':x@V[f],'equalPC':x@V[f][:,:equal],'complete_family':allx,'family80':allx@pca(allx[:,0]),'IQR':robust,'low_missing':z[:,:,low]}
 for mode,y in panels.items():
  primary=mode=='common'
  for label,sel,ts in [('all',np.ones(len(p),bool),[0,2]),('complete',complete,range(4))]:
   bt=draws(p[sel]) if primary else None;b0=None
   for t in ts:
    xx=y[sel,t];assert np.isfinite(xx).all()
    rv=report(f,mode,label,times[t],xx,p[sel],bt,b0)
    if t==0:b0=rv
    if primary:attribution(f,label+'_'+times[t],xx,p[sel],fmap.Germain[ix])
  if mode in ('common','common80','equalPC'):geometry(y,complete,mode)
 for label,sel in [('all',np.ones(len(p),bool)),('complete',complete)]:
  for name,j,k in [('residual',0,2)]+([('day1',0,1),('day2',2,3),('recovery',1,2)] if label=='complete' else []):
   report(f,'change',label,name,x[sel,k]-x[sel,j],p[sel],draws(p[sel]))
b=pd.DataFrame(bells)
assert b.rho.notna().all()
b['q']=b.groupby('group').p.transform(lambda x:stats.false_discovery_control(x))
for n,rows in [('posthoc_self',extra),('dispersion',rs),('chemistry',chemres),('bell',b),('loadings',loads),('responses',tra),('alignment',within),('persistence',near)]:save(n,rows)
print(pd.DataFrame(rs).query("mode in ['common','change']").round(3).to_string(index=False))
print(b[b.group=='P'].sort_values('p').head(4))
dump(out/'checks.json',dict(complete=int(complete.sum()),B=len(b),equal_PC=equal,dispersion=len(rs),geometry=len(tra),attribution_checked=True))


"""Geometry under a common baseline basis. Pair summaries are descriptive dependent observations."""
import numpy as np
from scipy.spatial.distance import pdist,squareform,cdist
from scipy.stats import spearmanr
import pandas as pd
from collections import defaultdict

def cor(a,b):
    ok=np.isfinite(a)&np.isfinite(b)
    return spearmanr(a[ok],b[ok]).statistic if ok.sum()>2 and np.ptp(a[ok]) and np.ptp(b[ok]) else np.nan

def rank5(d):
    # Fractional membership for distance ties at rank five.
    d=d.copy();np.fill_diagonal(d,np.inf);bound=np.partition(d,4,axis=1)[:,4,None]
    near=d<bound;ties=d==bound
    return near+ties*(5-near.sum(1,keepdims=True))/ties.sum(1,keepdims=True)

def nrm(x):return np.linalg.norm(x,axis=1)
def orient(x,center):
    v=x-center;r=nrm(v);return r,np.divide(v,r[:,None],out=np.full_like(v,np.nan),where=r[:,None]>1e-12)
def qtl(a):
    a=a[np.isfinite(a)]
    return np.quantile(a,[.05,.25,.50,.75,.95]) if len(a) else [np.nan]*5

def fit(x,train,scale):
    m=x[train].mean(0);s=x[train].std(0,ddof=1)
    if scale=='native': s=np.ones_like(s)
    elif scale=='IQR':
        # retain low-variation axes with fallback SD, exposing them in the output
        iqr=np.diff(np.quantile(x[train],[.25,.75],axis=0),axis=0)[0]/1.349
        s=np.where(iqr>1e-12,iqr,s)
    ok=x[train].std(0,ddof=1)>1e-12
    return m,s,ok

def decompose(x):
    _,s,w=np.linalg.svd(x,full_matrices=False)
    sign=np.sign(w[np.arange(len(w)),np.abs(w).argmax(1)])
    return s*s,w*sign[:,None]

def count(e,t):return min(len(e),np.searchsorted(np.cumsum(e)/e.sum(),t)+1)
def rms(d):return np.sqrt(np.mean(d*d))

class Results:
    def __init__(self):
        self.tables=defaultdict(list);self.cross={};self.blk={}

    def add(self,table,**row):self.tables[table].append(row)

    def measure(self,name,rep,x,y,ids,g,yids,orig,deep,origin_tag='control'):
        d=squareform(pdist(x));nn=rank5(d);tri=np.triu_indices(len(x),1)
        p=d[np.ix_(g,g)][np.triu_indices(g.sum(),1)];c=d[np.ix_(~g,~g)][np.triu_indices((~g).sum(),1)]
        if rms(c)==0:return
        ratio=rms(p)/rms(c);base=orig if orig is not None else d
        overlap=np.minimum(nn,rank5(base)).sum(1)/5
        self.add('geometry',context=name,representation=rep,dimensions=x.shape[1],patients=g.sum(),controls=(~g).sum(),PP_RMS=rms(p),CC_RMS=rms(c),PC_RMS=rms(d[np.ix_(g,~g)]),ratio=ratio,rho_dist=cor(d[tri],base[tri]),top5=overlap.mean(),patient_neighbors_of_cases=(nn[g][:,g].sum(1)/5).mean(),patient_neighbors_of_controls=(nn[~g][:,g].sum(1)/5).mean())
        if not deep:return
        ctrlmean=x[~g].mean(0);r,u=orient(x,ctrlmean)
        self.blk[(name,rep)]=(pd.Series(r,index=ids),d,ids)
        if rep=='block80':self.cross[name]=(pd.Series(r,index=ids),d,ids)
        for origin,center in [('controls',ctrlmean),('pooled',x.mean(0))]:
            rad,unit=orient(x,center)
            for label,sel in [('P',g),('C',~g)]:
                v=unit[sel];pair=np.clip((v@v.T)[np.triu_indices(len(v),1)],-1,1)
                angle=np.degrees(np.arccos(pair));q=qtl(angle);valid=np.isfinite(pair)
                lengths=rad[sel];den=lengths.sum()
                self.add('angles',context=name,representation=rep,origin=origin,group=label,pairs_valid=valid.sum(),pairs_total=len(pair),r_median=np.median(lengths),p05=q[0],p25=q[1],median=q[2],p75=q[3],p95=q[4],fraction_over_135=(angle[valid]>135).mean() if valid.any() else np.nan,cancellation=1-np.linalg.norm((x[sel]-center).sum(0))/den if den else np.nan)
        for i in np.flatnonzero(~g):
            keep=~g.copy();keep[i]=False
            # Pair RMS squared = 2 * trace(sample covariance).
            adjusted=np.sqrt(2*x[keep].var(0,ddof=1).sum())
            self.add('control_influence',context=name,representation=rep,omitted=ids[i],ratio_omit=rms(p)/adjusted if adjusted else np.nan,median_case_radius_change=np.median(nrm(x[g]-x[keep].mean(0))-r[g]))
        for i in range(len(ids)):
            self.add('profiles',context=name,representation=rep,donor=ids[i],group='P' if g[i] else 'C',control_radius=r[i],top5_retained=overlap[i])
        if y is None:return
        ix=ids.get_indexer(yids);ok=ix>=0
        for label,sel in [('P',g),('C',~g)]:
            mask=ok.copy();mask[ok]=sel[ix[ok]]
            a=x[ix[mask]];b=y[mask];n=len(a)
            if n<2:continue
            between=cdist(a,b);own=between.diagonal();off=~np.eye(n,dtype=bool)
            less=(own[:,None]<between)+.5*(own[:,None]==between)
            r1,u1=orient(a,ctrlmean);r2,u2=orient(b,ctrlmean)
            angles=np.degrees(np.arccos(np.clip(np.sum(u1*u2,axis=1),-1,1)))
            self.add('persistence',context=name,representation=rep,group=label,paired=n,comparisons=n*(n-1),own_vs_other=less[off].mean(),own_other_rms=rms(own)/rms(between[off]) if rms(between[off]) else np.nan,rotation_median=qtl(angles)[2],radius_rho=cor(r1,r2),own_median=np.median(own),other_median=np.median(between[off]))
            for j,i in enumerate(yids[mask]):
                self.add('paired_profiles',context=name,representation=rep,donor=i,group=label,baseline_radius=r1[j],followup_radius=r2[j],movement=own[j],rotation=angles[j],own_percentile=(less[j].sum()-.5)/(n-1))

def analyze(res,name,frame,second,labs,groups,out,is_rna):
    ids=frame.index;g=groups.loc[ids].to_numpy(bool);assert 0<g.sum()<len(ids)
    xx=frame.to_numpy(float);yy=None if second is None else second[frame.columns].to_numpy(float)
    assert np.isfinite(xx).all() and (yy is None or np.isfinite(yy).all())
    yids=None if second is None else second.index
    compos=name in ['KEGG','Species'];primary='native' if compos else 'SD'
    base=None
    for basis,train,scale in [('pooled',np.ones(len(g),bool),primary),('controls',~g,primary),('IQR',np.ones(len(g),bool),'IQR')]:
        if basis=='IQR' and (compos or not (name=='Quest' or is_rna)):continue
        m,s,ok=fit(xx,train,scale);axes=frame.columns[ok]
        if basis=='pooled':
            for axis,keep in zip(frame.columns,ok):res.add('axis_dictionary',context=name,axis=axis,system=labs[axis],eligible=keep)
        if not len(axes):continue
        X=(xx[:,ok]-m[ok])/s[ok];Y=None if yy is None else (yy[:,ok]-m[ok])/s[ok]
        blocks=labs.loc[axes].to_numpy(); names=np.unique(blocks)
        bank=defaultdict(list);after=defaultdict(list);gram=np.zeros((train.sum(),train.sum()));full=X[train]@X[train].T
        spectra=[];vectors={};loading={};rows=[]
        for k in names:
            mask=blocks==k;a=X[:,mask];b=None if Y is None else Y[:,mask];e,w=decompose(a[train]);v=a@w.T;v2=None if b is None else b@w.T
            gram+=v[train]@v[train].T
            for key,n in [('block70',count(e,.70)),('block80',count(e,.80)),('block90',count(e,.9)),('one',1),('two',min(2,len(e))),('equal',count(e,.80)),('means',1)]:
                weight=np.sqrt(e[:n].sum()/(train.sum()-1)) if key=='equal' else 1
                bank[key].append(a.mean(1,keepdims=True) if key=='means' else v[:,:n]/weight)
                if b is not None:after[key].append(b.mean(1,keepdims=True) if key=='means' else v2[:,:n]/weight)
            if basis=='pooled':
                n=count(e,.80);weights=w[:n]
                res.add('spectrum',context=name,system=k,features=mask.sum(),effective=e.sum()**2/(e@e),components=n,retained=e[:n].sum()/e.sum(),dominant_axis=axes[mask][np.abs(w[0]).argmax()])
                safe=str(len(vectors));vectors[safe]=v[:,:n];loading[safe]=weights
                rows.append((safe,k,axes[mask].tolist(),(e/(train.sum()-1)).tolist()))
                if is_rna:
                    for vis,mat,gg in [('basal',a,g)]+([] if b is None else [('post',b,groups.loc[yids].to_numpy(bool))]):
                        for gr,choose in [('P',gg),('C',~gg)]:
                            ev,_=decompose(mat[choose]-mat[choose].mean(0))
                            res.add('spectrum_by_group',context=name,system=k,visit=vis,group=gr,effective=ev.sum()**2/(ev@ev) if ev@ev else np.nan)
                res.measure(name,'system/'+k,v[:,:n],None if b is None else v2[:,:n],ids,g,yids,squareform(pdist(a)),True)
        assert np.allclose(gram,full,atol=2e-7,rtol=1e-8)
        if basis=='pooled':
            keydir=out/name;keydir.mkdir(exist_ok=True)
            np.savez_compressed(keydir/'block80_scores.npz',ids=np.array(ids,dtype=str),**vectors)
            np.savez_compressed(keydir/'loadings.npz',**loading)
            (keydir/'axes_eigenvalues.json').write_text(__import__('json').dumps(rows))
            if is_rna:
                pd.DataFrame(np.corrcoef(X.T),index=axes,columns=axes).to_csv(keydir/'pathway_correlations.csv')
                pcs=np.column_stack([v[:,0] for v in vectors.values()])
                pd.DataFrame(np.corrcoef(pcs.T),index=names,columns=names).to_csv(keydir/'block_PC1_correlations.csv')
        e,w=decompose(X[train]);n=min(len(e),sum(v.shape[1] for v in bank['block80']))
        mats={'original':(X,Y),'global':(X@w[:n].T,None if Y is None else Y@w[:n].T)}
        mats.update({k:(np.column_stack(v),None if Y is None else np.column_stack(after[k])) for k,v in bank.items()})
        if base is None:base=squareform(pdist(X))
        for key,(a,b) in mats.items():
            if basis!='pooled' and key not in ['original','block80','global']:continue
            res.measure(name,key if basis=='pooled' else basis+'/'+key,a,b,ids,g,yids,base,basis=='pooled' and key in ['original','block80','global'])
        if basis=='pooled' and is_rna and Y is not None:
            for key in ['original','block80','global']:
                a,b=mats[key];align=ids.get_indexer(yids);assert (align>=0).all()
                res.measure(name,'post/'+key,b,None,yids,g[align],None,squareform(pdist(Y)),False)
                res.measure(name,'change/'+key,b-a[align],None,yids,g[align],None,squareform(pdist(Y-X[align])),False)

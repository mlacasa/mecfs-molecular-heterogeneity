"""Shared Gardella data alignment, control-centred geometry and model definitions."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata

MODEL = {'M0': [], 'M1': ['global'], 'M2': ['metabolic'], 'M3': ['global','metabolic'],
         'M4': ['global','metabolic','unit'], 'M5': ['global','metabolic','signed'],
         'D': ['unit'], 'M1U': ['global','unit']}
CONTRAST = [('M4','M3'), ('M4','M1'), ('M5','M3'), ('M1U','M1'), ('D','M1')]

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def load_data(inp):
    scores=np.load(inp/'block80_scores.npz',allow_pickle=False)
    weights=np.load(inp/'loadings.npz',allow_pickle=False)
    ids=scores['ids'].astype(str)
    assert len(set(ids))==len(ids)==168
    def metadata(name):
        d=pd.read_csv(inp/name,sep='\t').set_index('sample_id_0')
        assert d.index.is_unique and set(d.index)==set(ids)
        return d.loc[ids]
    hist=metadata('sample_metadata.tsv')
    pub=metadata('Gardella_metadata_new.tsv')
    grp=np.where(hist.phenotype=='HC','C','P')
    hist=hist[['vo2peak1','age','bmi','sex','test_site']].copy()
    pub=pub[['vo2_peak_binned','age_binned','bmi_binned','sex','test_site']].copy()
    for m in [hist,pub]:
        m.columns=['peak','age','bmi','sex','site']
        m['group']=grp
        m.reset_index(drop=True,inplace=True)
    assert (hist.sex==pub.sex).all() and (hist.site==pub.site).all()
    assert hist.peak.notna().equals(pub.peak.notna())
    raw=pd.read_csv(inp/'primary_TMM.csv',index_col=0)
    assert set(raw.columns)==set(ids) and raw.columns.is_unique and raw.index.is_unique
    axes=json.loads((inp/'axes_eigenvalues.json').read_text())
    ctr=grp=='C'
    original={}; inputs={}
    for key,domain,names,_ in axes:
        inputs[domain]=raw.loc[names,ids].to_numpy().T
        w=weights[key]
        flip=np.sign(w[np.arange(len(w)),np.argmax(abs(w),axis=1)])
        q=(scores[key]-scores[key][ctr].mean(0))*flip
        original[domain]=q
    assert sum(z.shape[1] for z in original.values())==22 and sum(x.shape[1] for x in inputs.values())==48
    prof=pd.read_csv(inp/'profiles.csv.gz').query("representation=='block80'").set_index('donor')
    assert set(prof.index)==set(ids) and (prof.loc[ids,'group'].to_numpy()==grp).all() and ctr.sum()==75
    features=make_features(original)
    radiuserr=float(np.max(abs(features['radius|All blocks']-prof.loc[ids,'control_radius'].to_numpy())))
    full=fit_geometry(inputs,hist,np.arange(len(hist)))
    recon=float(max(np.max(abs(full[k]-original[k])) for k in full))
    assert recon<1e-8 and radiuserr<1e-8
    hist.index=pub.index=pd.RangeIndex(len(ids))
    return hist,pub,inputs,features,dict(reconstruction_max_error=recon,radius_max_error=radiuserr,
         unit_squared_norm_max_error=float(np.max(abs(sum(v*v for k,v in features.items() if k.startswith('unit direction|'))-1))))

def fit_geometry(inputs,meta,train):
    """Apply training means, SD, variance retention, loading orientation and HC centre."""
    train=np.asarray(train)
    assert len(set(train))==len(train)
    ctrl=train[meta.group.to_numpy()[train]=='C']
    assert len(ctrl)>1
    blocks={}
    for domain,x in inputs.items():
        mu=x[train].mean(0)
        sd=x[train].std(0,ddof=1)
        assert np.all(sd>1e-12)
        z=(x-mu)/sd
        _,s,v=np.linalg.svd(z[train],full_matrices=False)
        k=1+np.searchsorted((s*s).cumsum()/(s*s).sum(),.8)
        v=v[:k].copy()
        v*=np.sign(v[np.arange(k),abs(v).argmax(1)])[:,None]
        blocks[domain]=(z-z[ctrl].mean(0))@v.T
    return blocks

def make_features(blocks):
    allz=np.column_stack(list(blocks.values()))
    radius=np.linalg.norm(allz,axis=1)
    assert np.all(radius>1e-12)
    feat={'radius|All blocks':radius}
    feat.update({'radius|'+k:np.linalg.norm(v,axis=1) for k,v in blocks.items()})
    for kind in ['coordinate','unit direction']:
        for domain,q in blocks.items():
            for j in range(q.shape[1]):
                feat[f'{kind}|{domain} PC{j+1}']=q[:,j] if kind=='coordinate' else q[:,j]/radius
    return feat

def molecular(feat):
    return dict(global_=feat['radius|All blocks'],metabolic=feat['radius|metabolic'],
                unit=feat['unit direction|metabolic PC1'],signed=feat['coordinate|metabolic PC1'])

def covariates(df,with_site=True):
    cols={'intercept':np.ones(len(df)),'age':rankdata(df.age),'bmi':rankdata(df.bmi)}
    for key in (['sex','site'] if with_site else ['sex']):
        for level in sorted(set(df[key]))[1:]:
            cols[key+'_'+level]=(df[key]==level).to_numpy(float)
    return cols

def model_inputs(df, features, branch):
    base=covariates(df)
    mol={}
    for k,v in molecular(features).items():
        k='global' if k=='global_' else k
        x=v[df.index]
        mol[k]=rankdata(x) if branch=='rank' else (x-x.mean())/x.std(ddof=1)
    return rankdata(df.peak),base,mol

def resid(y,d):
    return y-d@np.linalg.lstsq(d,y,rcond=None)[0]

def partial(y,x,d):
    a=resid(y,d); b=resid(x,d)
    den=np.linalg.norm(a)*np.linalg.norm(b,axis=0)
    return (a@b)/np.maximum(den,1e-30)

def save(out,name,rows):
    df=pd.DataFrame(rows)
    p=out/(name+'.csv.gz' if len(df)>5000 else name+'.csv')
    df.to_csv(p,index=False,float_format='%.12g')
    return p

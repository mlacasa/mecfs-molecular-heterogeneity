"""Heteroscedasticity sensitivity conditional on the fixed design, 10,000 HC2 multiplier draws."""
from pathlib import Path
import argparse,json,time,platform
from datetime import datetime,timezone
from gardella_common import sha
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from gardella_common import load_data,covariates,save
from gardella_permutation import abs_t,pval

def wild(y,x,d,sgn):
    q=np.linalg.qr(d)[0];h=(q*q).sum(1)
    ey=y-q@(q.T@y); rx=x-q@(q.T@x); rx/=np.linalg.norm(rx,axis=0)
    yy=y-ey+sgn*ey/np.sqrt(1-h); pr=yy-(yy@q)@q.T
    rho=(pr@rx)/np.linalg.norm(pr,axis=1)[:,None]
    orig=(ey@rx)/np.linalg.norm(ey)
    gain=rho**2*((pr*pr).sum(1)/np.sum((yy-yy.mean(1,keepdims=True))**2,axis=1))[:,None]
    obs_gain=orig**2*(ey@ey)/np.sum((y-y.mean())**2)
    return orig,rho,obs_gain,gain

def main(work):
    start=datetime.now(timezone.utc).isoformat();t=time.monotonic()
    hist,pub,_,feat,_=load_data(work/'inputs'); rows=[]; raw=np.column_stack(list(feat.values())); labels=list(feat)
    for j,(release,meta) in enumerate([('continuous',hist),('ordinal',pub)]):
        allgr={}
        for g,group in enumerate(['P','C']):
            df=meta.dropna().query('group==@group');y=rankdata(df.peak)
            d=np.column_stack(list(covariates(df).values()));x=rankdata(raw[df.index],axis=0)
            seed=1384530+10*j+g
            signs=np.random.default_rng(seed).choice(np.array([-1.,1.]),size=(10000,len(y)))
            obs,rho,_,_=wild(y,x,d,signs);maxrho=abs(rho).max(1)
            tdf=len(y)-d.shape[1]-1
            allgr[group]=abs_t(maxrho,tdf)
            for k,name in enumerate(labels):
                p1,e1,_=pval(abs(rho[:,k]),abs(obs[k]));pg,eg,_=pval(maxrho,abs(obs[k]))
                rows.append(dict(release=release,group=group,estimand='screen partial rank correlation',feature=name,
                    observed=obs[k],p_single=p1,mcse_single=e1,p_family=pg,mcse_family=eg,
                    abs_t=abs_t(obs[k],tdf),seed=seed,draws=len(signs)))
            a=[i for i,k in enumerate(labels) if not k.startswith('radius|')]
            dr=np.column_stack([d,x[:,labels.index('radius|All blocks')],x[:,labels.index('radius|metabolic')]])
            _,_,og,ng=wild(y,x[:,a],dr,signs);mx=ng.max(1)
            for k,i in enumerate(a):
                p1,e1,_=pval(ng[:,k],og[k]);pg,eg,_=pval(mx,og[k])
                rows.append(dict(release=release,group=group,estimand='gain beyond both radii',feature=labels[i],
                    observed=og[k],p_single=p1,mcse_single=e1,p_family=pg,mcse_family=eg,seed=seed,draws=len(signs)))
        mm=np.maximum(allgr['P'],allgr['C'])
        for row in rows:
            if row['release']==release and 'abs_t' in row:
                row['p_joint'],row['mcse_joint'],_=pval(mm,row['abs_t'])
    save(work/'output','A4_A5_wild_HC2',rows)
    (work/'output'/'wild_verification.json').write_text(json.dumps(dict(start_utc=start,finish_utc=datetime.now(timezone.utc).isoformat(),duration_seconds=time.monotonic()-t,rows=len(rows),errors=0,draws_per_release_group=10000,seed='1384530 + 10*release_index + group_index',python=platform.python_version(),script_sha256=sha(__file__)),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);main(p.parse_args().work)

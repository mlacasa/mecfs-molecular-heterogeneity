"""Restricted Freedman–Lane screening and radial-null gain, fixed representation."""
import math
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from gardella_common import covariates, resid, save

SEED=1384501

def permutations(df,b,rng):
    n=len(df)
    perm=np.tile(np.arange(n),(b,1))
    groups=df.groupby(['sex','site'],sort=True).indices
    for ix in groups.values():
        perm[:,ix]=ix[rng.random((b,len(ix))).argsort(axis=1)]
    return perm,groups

def null_screen(y,x,d,perm):
    q=np.linalg.qr(d)[0]
    assert np.linalg.matrix_rank(d)==d.shape[1]
    ry=y-q@(q.T@y); rx=x-q@(q.T@x)
    rx/=np.linalg.norm(rx,axis=0)
    obs=(ry@rx)/np.linalg.norm(ry)
    pseudo=(y-ry)[None,:]+ry[perm]
    pr=pseudo-(pseudo@q)@q.T
    rho=(pr@rx)/np.linalg.norm(pr,axis=1)[:,None]
    ss=np.sum((pseudo-pseudo.mean(1)[:,None])**2,axis=1)
    sse=np.sum(pr**2,axis=1)
    gain=rho**2*(sse/ss)[:,None]
    original_gain=obs**2*((ry@ry)/np.sum((y-y.mean())**2))
    return obs,rho,original_gain,gain

def abs_t(r,df):
    return abs(r)*np.sqrt(df/np.maximum(1e-12,1-r*r))

def pval(x,t):
    hits=int(np.count_nonzero(x>=t))
    p=(hits+1)/(len(x)+1)
    return p,np.sqrt(p*(1-p)/len(x)),hits

def run(out,hist,pub,feat,arch):
    names=list(feat)
    raw=np.column_stack(list(feat.values()))
    assert raw.shape==(168,53)
    rows=[]; nullrows=[]; gains=[]; diagnostics=[]; maxs=[]; strata=[]; pil=[]
    for rid,(release,meta) in enumerate([('continuous',hist),('ordinal',pub)]):
        meta=meta.dropna()
        for phase,b in [('pilot',200),('main',10000)]:
            joint={}; prepared={}
            for gid,group in enumerate(['P','C']):
                df=meta[meta.group==group]
                d=np.column_stack(list(covariates(df).values()))
                y=rankdata(df.peak); x=rankdata(raw[df.index],axis=0)
                seed=SEED+100*rid+10*gid+(phase=='main')
                perms,blocks=permutations(df,b,np.random.default_rng(seed))
                obs,null,_,_=null_screen(y,x,d,perms)
                df_t=len(df)-d.shape[1]-1
                maxrho=abs(null).max(1); tmax=abs_t(null,df_t).max(1)
                joint[group]=tmax
                prepared[group]=(obs,null,df_t,maxrho)
                reference=arch.query('release==@release and group==@group and omitted_site=="none"')
                expected=reference.set_index(reference.kind+'|'+reference.measure).loc[names,'partial'].to_numpy()
                err=float(max(abs(obs-expected)))
                assert err<2e-10
                if phase=='main':
                    size=math.prod(math.factorial(len(v)) for v in blocks.values())
                    for (sex,site),ix in blocks.items():
                        strata.append(dict(release=release,group=group,sex=sex,site=site,n=len(ix),
                                           reduced_residual_sd=np.std(resid(y,d)[ix],ddof=1)))
                    diagnostics.append(dict(release=release,group=group,n=len(df),design_rank=d.shape[1],
                        reduced_df=len(df)-d.shape[1],test_df=df_t,valid_index_assignments=str(size),
                        seed=seed,draws=b,actual_distinct_draws=np.unique(perms,axis=0).shape[0],
                        anchor_max_error=err))
                radial=np.column_stack([d,x[:,names.index('radius|All blocks')],x[:,names.index('radius|metabolic')]])
                direction_idx=[k for k,n in enumerate(names) if n.split('|')[0]!='radius']
                dnames=[names[k] for k in direction_idx]
                _,_,og,ng=null_screen(y,x[:,direction_idx],radial,perms)
                masks={'signed22':np.array([n.startswith('coordinate|') for n in dnames]),
                       'unit22':np.array([n.startswith('unit direction|') for n in dnames]),
                       'all44':np.ones(44,dtype=bool)}
                gainmax={n:ng[:,mask].max(1) for n,mask in masks.items()}
                if phase=='main':
                    for j,n in enumerate(dnames):
                        typ='signed22' if n.startswith('coordinate|') else 'unit22'
                        pa,sa,ha=pval(ng[:,j],og[j]); pm,sm,hm=pval(gainmax['all44'],og[j])
                        pf,sf,hf=pval(gainmax[typ],og[j])
                        gains.append(dict(release=release,group=group,feature=n,n=len(df),delta_R2=og[j],
                            p_conditional=pa,mcse_conditional=sa,p_max_kind=pf,mcse_max_kind=sf,
                            p_max_44=pm,mcse_max_44=sm,hits_conditional=ha,hits_max_44=hm,permutations=b))
                for i in range(b):
                    nullrows.append(dict(release=release,phase=phase,group=group,draw=i+1,
                        max_abs_r=maxrho[i],max_abs_t=tmax[i],
                        max_delta_R2_signed=gainmax['signed22'][i],max_delta_R2_unit=gainmax['unit22'][i],
                        max_delta_R2_pooled=gainmax['all44'][i],
                        met_unit_delta_R2=ng[i,dnames.index('unit direction|metabolic PC1')],
                        met_signed_delta_R2=ng[i,dnames.index('coordinate|metabolic PC1')]))
            jointmax=np.maximum(joint['P'],joint['C'])
            for label,values,size in [('P',prepared['P'][3],53),('C',prepared['C'][3],53),('P+C',jointmax,106)]:
                q=np.quantile(values,[.9,.95,.99]); maxs.append(dict(release=release,phase=phase,
                    family=label,n_features=size,metric='abs_t' if label=='P+C' else 'abs_partial_r',
                    draws=b,q90=q[0],q95=q[1],q99=q[2]))
            for group,(obs,null,df_t,maxrho) in prepared.items():
                for j,n in enumerate(names):
                    indiv=abs(null[:,j]); v=abs(obs[j]); pp,sm,h=pval(indiv,v)
                    pg,sg,hg=pval(maxrho,v); pj,sj,hj=pval(jointmax,abs_t(obs[j],df_t))
                    row=dict(release=release,group=group,feature=n,observed_partial_r=obs[j],
                        observed_abs_t=abs_t(obs[j],df_t),p_individual=pp,mcse_individual=sm,
                        p_max_group=pg,mcse_group=sg,p_max_joint=pj,mcse_joint=sj,
                        hits_individual=h,hits_group=hg,hits_joint=hj,permutations=b,
                        percentile_group=100*np.mean(maxrho<=v),percentile_joint=100*np.mean(jointmax<=abs_t(obs[j],df_t)))
                    (rows if phase=='main' else pil).append(row)
    for n,table in [('A4_screen',rows),('A4_null_draws',nullrows),('A4_max_quantiles',maxs),
                    ('A4_exchangeability',diagnostics),('A4_blocks',strata),('A4_pilot',pil),
                    ('A5_gain_calibration',gains)]:
        save(out,n,table)

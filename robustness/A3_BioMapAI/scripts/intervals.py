"""Stratified donor bootstrap, conditional on fixed archived axes. Each model has a resumable checkpoint."""
from pathlib import Path
import hashlib
import argparse
import json
import time
from analysis import CFG,ROOT,TABLE,QA,inputs,propensity,groupvar,checkclose
import numpy as np
import pandas as pd

def main(scratch):
    meta,_,blocks=inputs(scratch)
    systems=CFG['primary']
    original=meta.P.to_numpy()
    all_rows=[]
    started=time.time()
    fingerprint=hashlib.sha256(b''.join(p.read_bytes() for p in [ROOT/'config/a3.json', QA/'inputs.json',ROOT/'scripts/analysis.py',Path(__file__)])).hexdigest()
    checkpoints=ROOT/'logs'/'checkpoint'/fingerprint
    checkpoints.mkdir(parents=True,exist_ok=True)
    for index,(model,cols) in enumerate({'C0':[],**CFG['models']}.items()):
        cache=checkpoints/(model+'.csv.gz')
        if cache.exists():
            frame=pd.read_csv(cache)
            assert frame.rep.nunique()==CFG['n_boot'] and (frame.model==model).all()
            all_rows.append(frame);continue
        valid=meta[cols].notna().all(axis=1).to_numpy()
        x=meta.loc[valid,cols].to_numpy(float);g=original[valid]
        Z=[(blocks[k][1]@blocks[k][2])[valid] for k in systems]
        slices=np.cumsum([0,*[s.shape[1] for s in Z]])
        z=np.column_stack(Z)
        p=np.where(g)[0];c=np.where(~g)[0]
        group=np.r_[np.ones(len(p),bool),np.zeros(len(c),bool)]
        seed_id={'C0':0,'C1':0,'C2':1,'C4_renal':2,'C4_inflammation':2}[model]
        rng=np.random.default_rng(np.random.SeedSequence([CFG['seed'],seed_id]))
        data=[]
        for i in range(CFG['n_boot']):
            take=np.r_[rng.choice(p,len(p)),rng.choice(c,len(c))]
            zz=z[take]; xx=x[take]
            estimates={'full_fixed' if model=='C0' else 'complete_fixed':(zz,None)}
            if model!='C0':
                design=np.column_stack([np.ones(len(take)),group,xx])
                coef,_,rank,_=np.linalg.lstsq(design,zz,rcond=None)
                res=zz-design@coef
                estimates['residual_fixed']=(res if rank==design.shape[1] else None,None)
                try:
                    e,weights=propensity(xx,group)
                    estimates['overlap_fixed']=(zz,weights)
                except (ValueError,np.linalg.LinAlgError,FloatingPointError):
                    estimates['overlap_fixed']=(None,None)
            for branch,(v,w) in estimates.items():
                ratios=np.full(len(systems),np.nan)
                if v is not None:
                    pv,cv=groupvar(v,group,w)
                    ratios=np.sqrt(np.add.reduceat(pv,slices[:-1])/np.add.reduceat(cv,slices[:-1]))
                data.append([model,i,branch,*ratios])
        frame=pd.DataFrame(data,columns=['model','rep','branch',*systems])
        frame.to_csv(cache,index=False);all_rows.append(frame)
    draws=pd.concat(all_rows,ignore_index=True)
    draws.to_csv(TABLE/'A3_bootstrap_draws.csv.gz',index=False)
    long=draws.melt(id_vars=['model','rep','branch'],var_name='system',value_name='ratio')
    summary=long.groupby(['model','branch','system'],sort=False).ratio.agg(successful='count',low=lambda v:v.quantile(.025),median='median',high=lambda v:v.quantile(.975)).reset_index()
    summary['failed']=CFG['n_boot']-summary.successful
    summary.to_csv(TABLE/'A3_intervals.csv',index=False)
    (QA/'bootstrap.json').write_text(json.dumps(dict(seed=CFG['seed'],draws_per_model=CFG['n_boot'],max_failed=int(summary.failed.max()),interval='2.5th to 97.5th percentiles conditional on primary fixed basis; both nuisance fits reestimated; C4 models share donor draws.',seconds=time.time()-started),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--scratch',type=Path,required=True)
    main(p.parse_args().scratch)

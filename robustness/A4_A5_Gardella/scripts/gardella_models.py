"""Fixed-space nested rank models, donor bootstrap, influence, interaction."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from gardella_common import MODEL,CONTRAST,model_inputs,resid,save,covariates,molecular

def fit_all(df,feat,branch,detail=False):
    y,base,mol=model_inputs(df,feat,branch)
    n=len(df); tss=((y-y.mean())**2).sum(); rows={}; coefficients=[]
    for model,keys in MODEL.items():
        cols={**base,**{k:mol[k] for k in keys}}
        d=np.column_stack(list(cols.values()))
        beta,_,p,_=np.linalg.lstsq(d,y,rcond=None)
        if p!=d.shape[1]: raise ValueError('rank-deficient model '+model)
        er=y-d@beta; sse=er@er
        rows[model]=dict(n=n,p=p,R2=1-sse/tss,adj_R2=1-(sse/(n-p))/(tss/(n-1)),
            SSE=sse,residual_SE=np.sqrt(sse/(n-p)),RMSE=np.sqrt(sse/n),
            direction_beta=(beta[-1] if keys and keys[-1] in ('signed','unit') else np.nan))
        if detail:
            xx=d[:,1:]
            cond=np.linalg.cond((xx-xx.mean(0))/xx.std(0)) if xx.shape[1] else 1
            h=(np.linalg.qr(d)[0]**2).sum(1)
            cooks=(er**2/(p*sse/(n-p)))*h/(1-h)**2
            rows[model].update(condition_number_standardized=cond,max_cooks_distance=cooks.max(),
                n_cooks_above_4_over_n=np.sum(cooks>4/n),max_leverage=h.max())
            for j,(k,x) in enumerate(cols.items()):
                other=np.delete(d,j,axis=1)
                if j:
                    rx=resid(x,other); ry=resid(y,other); var=np.dot(rx,rx)
                    pr=(rx@ry)/(np.linalg.norm(ry)*np.sqrt(var)); vif=np.sum((x-x.mean())**2)/var
                else:pr=vif=np.nan
                coefficients.append(dict(model=model,term=k,beta=beta[j],partial_r=pr,VIF=vif))
    comps=[]
    for full,reduced in CONTRAST:
        a=rows[full]; b=rows[reduced]
        nested=set(MODEL[reduced]).issubset(MODEL[full])
        comps.append(dict(full=full,reduced=reduced,nested=nested,delta_R2=a['R2']-b['R2'],
            partial_R2=(b['SSE']-a['SSE'])/b['SSE'] if nested else np.nan,
            error_change_RMSE=a['RMSE']-b['RMSE']))
    return rows,coefficients,comps

def interaction(df,feat):
    # A pooled rank scale identifies a difference of slopes on a common scale.
    base=covariates(df); g=(df.group=='P').to_numpy(float)
    y=rankdata(df.peak); y=(y-y.mean())/y.std(ddof=1)
    mol=molecular(feat)
    def zr(v):
        x=rankdata(v[df.index]);return (x-x.mean())/x.std(ddof=1)
    r=zr(mol['global_']); u=zr(mol['unit'])
    base.update(diagnosis=g,global_radius=r,unit=u)
    extra={'common':{},'radial_interaction':{'G_x_radius':g*r},
           'covariate_and_radial_interactions':{**{'G_x_'+k:g*x for k,x in base.items() if k not in
            ['intercept','diagnosis','global_radius','unit']},'G_x_radius':g*r}}
    out=[]
    for label,add in extra.items():
        a=np.column_stack(list({**base,**add}.values())); d=np.column_stack([a,g*u])
        if np.linalg.matrix_rank(d)<d.shape[1]:continue
        e0=resid(y,a); e=resid(y,d)
        beta=np.linalg.lstsq(d,y,rcond=None)[0][-1]; dss=e0@e0-e@e
        out.append(dict(model=label,n=len(df),rank=d.shape[1],interaction_std_beta=beta,
                        partial_R2=dss/(e0@e0),delta_R2=dss/((y-y.mean())@(y-y.mean()))))
    return out

def strata_indices(df):
    return [v for v in df.groupby(['group','site','sex'],sort=True).indices.values()]

def summary_frame(frame,keys,values):
    rows=[]
    for labels,sub in frame.groupby(keys,dropna=False):
        for k in values:
            v=sub[k].dropna().to_numpy()
            if len(v):
                q=np.quantile(v,[.025,.5,.975])
                rows.append(dict(**dict(zip(keys,labels)),metric=k,n_valid=len(v),mean=v.mean(),
                    sd=v.std(ddof=1),q025=q[0],median=q[1],q975=q[2]))
    return rows

def run(out,hist,feat,draws=2000):
    rows=[]; coef=[]; comps=[]; boots=[]; bootc=[]; boot_valid=[]; loo=[]
    inter=[]; interb=[]
    meta=hist.dropna()
    for group in ['P','C']:
        df=meta[meta.group==group]
        blocks=strata_indices(df)
        for branch in ['rank','standardized_continuous']:
            kwargs=dict(group=group,branch=branch)
            r,c,cc=fit_all(df,feat,branch,True)
            rows.extend(dict(**kwargs,model=k,**v) for k,v in r.items())
            coef.extend(dict(**kwargs,**v) for v in c)
            comps.extend(dict(**kwargs,**v) for v in cc)
            rng=np.random.default_rng(1384510+int(group=='C'))
            for i in range(draws):
                ix=np.concatenate([rng.choice(v,len(v),replace=True) for v in blocks])
                try:
                    rr,_,cmp=fit_all(df.iloc[ix],feat,branch)
                except ValueError as e:
                    boot_valid.append(dict(**kwargs,draw=i+1,reason=str(e)));continue
                for k,v in rr.items():boots.append(dict(**kwargs,draw=i+1,model=k,**v))
                for v in cmp:bootc.append(dict(**kwargs,draw=i+1,**v))
            local=[]
            for i in range(len(df)):
                small=df.drop(index=df.index[i])
                rr,_,cmp=fit_all(small,feat,branch)
                for v in cmp:local.append(v)
                local.append(dict(full='M4',reduced='coefficient',delta_R2=rr['M4']['direction_beta']))
            for (full,red),sub in pd.DataFrame(local).groupby(['full','reduced']):
                x=sub.delta_R2.to_numpy()
                obs=r['M4']['direction_beta'] if red=='coefficient' else next(a['delta_R2'] for a in cc if a['full']==full and a['reduced']==red)
                loo.append(dict(**kwargs,full=full,reduced=red,metric='direction_beta' if red=='coefficient' else 'delta_R2',
                    n_deletions=len(x),original=obs,min=x.min(),median=np.median(x),max=x.max(),max_abs_change=max(abs(x-obs))))
        print('models/bootstrap completed',group,flush=True)
    for site in ['none',*sorted(meta.site.unique())]:
        df=meta if site=='none' else meta[meta.site!=site]
        inter.extend(dict(omitted_site=site,**v) for v in interaction(df,feat))
    rng=np.random.default_rng(1384512);blocks=strata_indices(meta)
    for i in range(draws):
        ix=np.concatenate([rng.choice(v,len(v),replace=True) for v in blocks])
        interb.extend(dict(draw=i+1,**v) for v in interaction(meta.iloc[ix],feat))
    ib=pd.DataFrame(interb); bb=pd.DataFrame(boots); bc=pd.DataFrame(bootc)
    tables={'A5_models':rows,'A5_coefficients':coef,'A5_nested_comparisons':comps,
        'A5_model_boot':boots,'A5_comparison_boot':bootc,'A5_delete_one':loo,
        'A5_interactions':inter,'A5_interaction_boot':interb,
        'A5_model_intervals':summary_frame(bb,['group','branch','model'],['R2','adj_R2','residual_SE','direction_beta']),
        'A5_comparison_intervals':summary_frame(bc,['group','branch','full','reduced'],['delta_R2','partial_R2','error_change_RMSE']),
        'A5_interaction_intervals':summary_frame(ib,['model'],['interaction_std_beta','partial_R2','delta_R2'])}
    for name,data in tables.items():save(out,name,data)
    pd.DataFrame(boot_valid,columns=['group','branch','draw','reason']).to_csv(out/'A5_invalid_boot.csv',index=False)

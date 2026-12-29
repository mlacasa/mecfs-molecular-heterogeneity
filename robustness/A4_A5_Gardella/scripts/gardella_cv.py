"""Nested, diagnosis-specific donor prediction from training-only geometry."""
import numpy as np
import pandas as pd
from gardella_common import fit_geometry,make_features,save

SEED=1384520
MODELS={'M0':[],'M1':['radius|All blocks'],'M2':['radius|metabolic'],
        'M3':['radius|All blocks','radius|metabolic'],
        'M4':['radius|All blocks','radius|metabolic','unit direction|metabolic PC1'],
        'M5':['radius|All blocks','radius|metabolic','coordinate|metabolic PC1'],
        'D':['unit direction|metabolic PC1']}

def folds(meta,ids,k,seed):
    ids=np.asarray(ids); rng=np.random.default_rng(seed)
    strata=meta.iloc[ids].copy(); strata['peak_available']=strata.peak.notna()
    result=np.full(len(meta),-1)
    for (_,available),frame in strata.groupby(['group','peak_available'],sort=True):
        totals=np.zeros(k,int)
        for _,sub in frame.groupby(['site','sex'],sort=True):
            indices=rng.permutation(sub.index)
            for start in range(0,len(indices),k):
                part=indices[start:start+k]
                order=np.lexsort((rng.random(k),totals))
                result[part]=order[:len(part)]
                totals[order[:len(part)]]+=1
    assert (result[ids]>=0).all()
    return result

def empirical(train,other):
    """Mid-distribution transform, fitted on and clipped by the training sample."""
    a=np.sort(train,axis=0)
    if a.ndim==1:
        return (np.searchsorted(a,other,'left')+np.searchsorted(a,other,'right'))/(2*len(a))
    return np.column_stack([empirical(train[:,j],other[:,j]) for j in range(train.shape[1])])

def design(meta,tr,te,with_site):
    d=np.column_stack([np.ones(len(meta)),*[empirical(meta[k].to_numpy()[tr],meta[k].to_numpy()) for k in ['age','bmi']]])
    for key in (['sex','site'] if with_site else ['sex']):
        vals=meta[key].to_numpy()
        levels=sorted(set(vals[tr]))
        assert set(vals[te]).issubset(levels)
        for level in levels[1:]:
            d=np.column_stack([d,(vals==level).astype(float)])
    return d[tr],d[te]

def fit_base(d,t,y):
    co,_,rank,_=np.linalg.lstsq(d,y,rcond=None)
    if rank!=d.shape[1]:raise ValueError('rank-deficient training predictors')
    return t@co

def predictions(meta,feat,training,test,group,with_site):
    keep=(meta.group.to_numpy()==group)&meta.peak.notna().to_numpy()
    tr=training[keep[training]];te=test[keep[test]]
    assert len(set(training)&set(test))==0 and len(te)>0
    d,t=design(meta,tr,te,with_site)
    assert len(tr)>d.shape[1]+3, "no residual degrees of freedom in the most extensive model"
    y=meta.peak.to_numpy()[tr]; actual=meta.peak.to_numpy()[te]
    labels=list(feat); matrix=np.column_stack(list(feat.values()))
    a=empirical(matrix[tr],matrix[tr]);b=empirical(matrix[tr],matrix[te])
    fixed={}
    for key,features in MODELS.items():
        ii=[labels.index(f) for f in features]
        fixed[key]=fit_base(np.column_stack([d,a[:,ii]]),np.column_stack([t,b[:,ii]]),y)
    radial_indices=[labels.index(t) for t in MODELS['M3']]
    d=np.column_stack([d,a[:,radial_indices]])
    t=np.column_stack([t,b[:,radial_indices]])
    ii=[j for j,l in enumerate(labels) if not l.startswith('radius|')]
    coeff=np.linalg.lstsq(d,a[:,ii],rcond=None)[0]
    ax=a[:,ii]-d@coeff; bx=b[:,ii]-t@coeff
    radial=fixed['M3'];ry=y-d@np.linalg.lstsq(d,y,rcond=None)[0]
    ss=(ax*ax).sum(0); direction={}
    for j,k in enumerate(ii):
        if ss[j]>1e-10:
            direction[labels[k]]=radial+bx[:,j]*((ax[:,j]@ry)/ss[j])
    assert np.allclose(fixed['M4'],direction['unit direction|metabolic PC1'])
    return te,actual,np.repeat(y.mean(),len(te)),fixed,direction

def choose(meta,inputs,outer_train,outer_test,with_site,seed):
    inner=folds(meta,outer_train,3,seed)
    losses={'P':[],'C':[]}
    for fold in range(3):
        tr=outer_train[inner[outer_train]!=fold];va=outer_train[inner[outer_train]==fold]
        assert not np.intersect1d(np.r_[tr,va],outer_test).size and not np.intersect1d(tr,va).size
        feat=make_features(fit_geometry(inputs,meta,tr))
        for group in ['P','C']:
            _,y,_,_,direction=predictions(meta,feat,tr,va,group,with_site)
            losses[group].append({k:np.sum((v-y)**2) for k,v in direction.items()})
    return losses

def metrics(y,p,b):
    e=y-p; sse=e@e
    slope,intercept=np.polyfit(p,y,1) if np.std(p)>1e-12 else (np.nan,np.nan)
    return dict(n=len(y),mean_error=np.mean(p-y),calibration_slope=slope,calibration_intercept=intercept,MAE=np.mean(abs(e)),MSE=sse/len(y),RMSE=np.sqrt(sse/len(y)),
                R2_out=1-sse/np.sum((y-b)**2),corr=np.corrcoef(y,p)[0,1] if len(y)>=3 and np.std(p)>0 else np.nan)

def summary(grouped):
    return {name:metrics(np.concatenate([z[0] for z in vals]),np.concatenate([z[1] for z in vals]),
                         np.concatenate([z[2] for z in vals])) for name,vals in grouped.items()}

def run(out,meta,inputs):
    total=np.arange(len(meta)); foldrows=[]; reps=[]; choices=[]; audits=[]; mix=[]
    for rep in range(21):
        site_holdout=rep==20; scheme='LOSO' if site_holdout else '5fold'
        outer=folds(meta,total,5,SEED+rep) if not site_holdout else meta.site.to_numpy()
        pooled={'P':{},'C':{}};seen=[]
        for fi,fold in enumerate(sorted(set(outer))):
            tr=total[outer!=fold];te=total[outer==fold]
            assert len(set(te)&set(tr))==0 and len(tr)+len(te)==168
            if site_holdout:assert set(meta.site[tr]).isdisjoint(set(meta.site[te]))
            feat=make_features(fit_geometry(inputs,meta,tr))
            losses=choose(meta,inputs,tr,te,not site_holdout,SEED+1000+10*rep+fi)
            seen.extend(te.tolist())
            for group in ['P','C']:
                ids,y,b,fix,dr=predictions(meta,feat,tr,te,group,not site_holdout)
                common=set(dr).intersection(*[a.keys() for a in losses[group]])
                assert 'unit direction|metabolic PC1' in common
                ranked=sorted((sum(a[k] for a in losses[group]),k) for k in common)
                best=ranked[0][1]; fix['CV2']=dr[best]
                choices.append(dict(scheme=scheme,repeat=rep+1 if not site_holdout else 1,fold=fold,group=group,selected=best,
                    common_candidates=len(common),inner_SSE=ranked[0][0],outer_train_n=len(tr),outer_test_n=len(te),
                    training_controls=int((meta.group[tr]=='C').sum()),retained_axes=(len(feat)-9)//2))
                for level,num in meta.iloc[ids].groupby(['sex','site']).size().items():
                    mix.append(dict(scheme=scheme,repeat=rep+1 if not site_holdout else 1,fold=fold,
                        group=group,sex=level[0],site=level[1],endpoint_n=num))
                base=metrics(y,fix['M3'],b)
                for model,pred in fix.items():
                    m=metrics(y,pred,b)
                    row=dict(scheme=scheme,repeat=rep+1 if not site_holdout else 1,fold=fold,group=group,model=model,**m)
                    row.update(delta_RMSE_vs_M3=m['RMSE']-base['RMSE'],delta_MSE_vs_M3=m['MSE']-base['MSE'],
                               delta_MAE_vs_M3=m['MAE']-base['MAE'])
                    foldrows.append(row);pooled[group].setdefault(model,[]).append((y,pred,b))
            audits.append(dict(scheme=scheme,repeat=rep+1 if not site_holdout else 1,fold=fold,
                outer_train=len(tr),outer_test=len(te),overlap=len(np.intersect1d(tr,te)),inner_folds=3,
                heldout_site_excluded_from_PCA=bool(site_holdout)))
        assert sorted(seen)==list(range(len(meta)))
        for group,hold in pooled.items():
            results=summary(hold);base=results['M3']
            for model,m in results.items():
                assert m['n']==(63 if group=='P' else 56)
                reps.append(dict(scheme=scheme,repeat=rep+1 if not site_holdout else 1,group=group,model=model,**m,
                    delta_RMSE_vs_M3=m['RMSE']-base['RMSE'],delta_MSE_vs_M3=m['MSE']-base['MSE'],
                    delta_MAE_vs_M3=m['MAE']-base['MAE']))
        if (rep+1)%5==0: print('CV repetitions completed',rep+1,flush=True)
    res=pd.DataFrame(reps)
    measures=['mean_error','calibration_slope','calibration_intercept','MAE','MSE','RMSE','R2_out','corr','delta_RMSE_vs_M3','delta_MSE_vs_M3','delta_MAE_vs_M3']
    tab=[]
    for (scheme,gr,model),a in res.groupby(['scheme','group','model']):
        tab.append(dict(scheme=scheme,group=gr,model=model,repetitions=len(a),n=int(a.n.iloc[0]),
                        **{k:float(a[k].mean()) for k in measures},min_delta_RMSE=a.delta_RMSE_vs_M3.min(),
                        max_delta_RMSE=a.delta_RMSE_vs_M3.max(),repetitions_lower_error=int((a.delta_RMSE_vs_M3<0).sum())))
    for name,values in [('A5_cv_folds',foldrows),('A5_cv_repetitions',reps),('A5_cv_summary',tab),
        ('A5_inner_selection',choices),('A5_fold_QA',audits),('A5_fold_composition',mix)]:
        save(out,name,values)

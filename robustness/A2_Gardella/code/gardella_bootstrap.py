"""D138 A2. Bootstrap over baseline donors and refit domain PCA before linking first-test peak."""
import argparse, hashlib, json, os, sys, time
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata, binom
from numpy.linalg import norm, eigh, lstsq

MEASURES=['global_radius','metabolic_radius','signed_PC1','unit_PC1']
ARMS=['fixed','refit_fixed_k','refit_80']
SEED=13862031

def coefficients(features, meta, selected):
    groups=[]
    for group in ('P','C'):
        sub=selected[(meta['group'][selected]==group)&meta['available'][selected]]
        xy=rankdata(np.column_stack((meta['vo2peak1'][sub],features[sub])),axis=0)
        design=np.column_stack([np.ones(len(sub)),rankdata(meta['age'][sub]),rankdata(meta['bmi'][sub]),meta['sex'][sub]=='M',meta['test_site'][sub]=='LA',meta['test_site'][sub]=='NYC'])
        err=xy-design@lstsq(design,xy,rcond=None)[0]
        err-=err.mean(axis=0)
        denom=norm(err[:,0])*norm(err[:,1:],axis=0)
        if np.linalg.matrix_rank(design)!=6 or np.any(denom<=1.e-9):
            raise ValueError('insufficient rank or residual variance')
        groups.append(err[:,0]@err[:,1:]/denom)
    return np.array(groups)

def descriptors(blocks,selected,meta):
    refinds=selected[meta['group'][selected]=='C']
    radius_sq=np.zeros((2,len(meta['group'])))
    dims=np.zeros((2,len(blocks)),dtype=int)
    for i,(block,x,reference,k) in enumerate(blocks):
        mean=x[selected].mean(axis=0)
        sd=x[selected].std(axis=0,ddof=1)
        if np.any(sd<1.e-12):
            raise ValueError('constant Hallmark')
        z=(x-mean)/sd
        cov=z[selected].T@z[selected]/(len(selected)-1)
        eig,v=eigh(cov)
        eig=eig[::-1]
        v=v[:,::-1]
        stop=np.searchsorted(np.cumsum(eig),.80*eig.sum())+1
        dims[:,i]=[k,stop]
        z-=z[refinds].mean(axis=0)
        pc=z@v[:,:max(k,stop)]
        for j,d in enumerate(dims[:,i]):
            radius_sq[j]+=np.sum(pc[:,:d]**2,axis=1)
        if block=='metabolic':
            signs=np.sign(v[:,0]@reference[0]) or 1.
            signed=pc[:,0]*signs
            radii=[norm(pc[:,:d],axis=1) for d in (k,stop)]
            fixed_top=reference[:2]
            top2=np.linalg.svd(fixed_top@v[:,:2],compute_uv=False)
            align=np.abs(reference[0]@v)
            detail=np.r_[v[:,0]*signs,eig[0]/eig.sum(),eig[0]-eig[1],(eig[0]-eig[1])/eig[0],align[0],np.argmax(align)+1,top2.min(),stop,k]
    totals=np.sqrt(radius_sq)
    if np.any(totals==0):raise ValueError('zero global radius')
    features=[np.column_stack([totals[j],radii[j],signed,signed/totals[j]]) for j in range(2)]
    return features,detail,dims[1]

def inputs(root):
    register=root/'GEOMETRIC_HETEROGENEITY_MULTICOhORT/articulo_visual_D138/v012/02_Repositorio/docs/pc1_input_register.json'
    paths={}
    for row in json.loads(register.read_text(encoding='utf-8-sig')):
        path=root/row['source']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
        paths[row['file']]=path
    scores=np.load(paths['block80_scores.npz'])
    ids=scores['ids'].astype(str)
    hist=pd.read_csv(paths['sample_metadata.tsv'],sep='\t').set_index('sample_id_0').loc[ids]
    x=pd.read_csv(paths['primary_TMM.csv'],index_col=0)
    links=np.load(paths['loadings.npz'])
    meta={k:hist[k].to_numpy() for k in ['age','bmi','sex','test_site','vo2peak1']}
    meta.update(group=np.where(hist.phenotype=='HC','C','P'),available=hist[['age','bmi','sex','test_site','vo2peak1']].notna().all(axis=1).to_numpy())
    axes=json.loads(paths['axes_eigenvalues.json'].read_text())
    blocks=[];rs=[];names=None
    for key,block,rows,_ in axes:
        a=x.loc[rows,ids].T.to_numpy()
        scored=scores[key]-scores[key][meta['group']=='C'].mean(axis=0)
        rs.append(np.sum(scored**2,axis=1))
        ref=links[key].copy()
        if block=='metabolic':
            ref[0]*=np.sign(ref[0,np.argmax(np.abs(ref[0]))])
            met=norm(scored,axis=1);signed=scored[:,0];names=rows
        blocks.append((block,a,ref,scored.shape[1]))
    global_r=np.sqrt(np.sum(rs,axis=0))
    fixed=np.column_stack((global_r,met,signed,signed/global_r))
    strata=list(pd.DataFrame({k:meta[k] for k in ['group','test_site','sex','available']}).groupby(['group','test_site','sex','available'],sort=True).indices.values())
    assert len(ids)==len(set(ids))==168 and sum(meta['available'])==119 and len(strata)==16
    return blocks,meta,fixed,strata,names

def endpoints(arr):
    return np.stack((arr[0],arr[1],arr[0]-arr[1]))

def run(root,destination):
    destination.mkdir(parents=True,exist_ok=True)
    blocks,meta,fixed,strata,names=inputs(root)
    n=168
    observed=coefficients(fixed,meta,np.arange(n))
    f,baseline,base_dims=descriptors(blocks,np.arange(n),meta)
    assert max(np.max(np.abs(v-fixed)) for v in f)<1.e-7
    reference_dir = Path(os.environ["D138_BASELINE_AGGREGATES"])
    reference = pd.read_csv(reference_dir / "pc1_associations.csv")
    reference = reference.query("release=='continuous' and subset=='all'").pivot(index="group", columns="measure", values="partial")
    np.testing.assert_allclose(observed, reference.loc[["P", "C"], MEASURES].to_numpy(), rtol=0, atol=0.00055)

    expected_dims=[x[-1] for x in blocks];assert sum(base_dims)==sum(expected_dims)==22
    dimnames=[i[0] for i in blocks]
    fields=['loading_'+x.replace('HALLMARK_','') for x in names]+['fraction_variance_PC1','eigengap','relative_gap','cosine_PC1','best_reference_PC1_match','min_top2_subspace_cosine','metabolic_dimension_80','metabolic_dimension_fixed']
    start=time.perf_counter()
    groupnames=['P','C','P_minus_C']
    def iteration(b):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,b]))
        draws=np.concatenate([rng.choice(group,len(group),replace=True) for group in strata])
        new,detail,dims=descriptors(blocks,draws,meta)
        corrs=np.array([endpoints(coefficients(s,meta,draws)) for s in [fixed,*new]])
        return corrs,detail,dims
    dest=destination
    def tranche(a,b):
        checkpoint=dest/f'checkpoint_{a:04}_{b:04}.npz'
        if checkpoint.exists():
            ck=np.load(checkpoint);return ck['est'],ck['diag'],ck['dims']
        est=np.full((b-a,3,3,4),np.nan);diag=np.full((b-a,len(fields)),np.nan);dims=np.full((b-a,len(blocks)),np.nan);fail=[]
        for j in range(a,b):
            try:est[j-a],diag[j-a],dims[j-a]=iteration(j)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:fail.append([j,str(err)])
        np.savez_compressed(checkpoint,est=est,diag=diag,dims=dims)
        (dest/f'failures_{a:04}_{b:04}.json').write_text(json.dumps(fail,indent=2))
        return est,diag,dims
    results=[tranche(0,50)]
    assert np.isfinite(results[0][0]).all()
    pilot_time=time.perf_counter()-start
    for lo in range(50,2000,250):results.append(tranche(lo,min(lo+250,2000)))
    est=np.concatenate([x[0] for x in results])
    def mcwidth(arr):
        """Approximate conservative 95% order-statistic half-width for a bootstrap endpoint."""
        arr=np.sort(arr[np.isfinite(arr)])
        maxwidth=0.
        for prob in (.025,.05,.95,.975):
            bounds=np.clip(binom.ppf([.025,.975],len(arr),prob).astype(int)+np.array([-1,0]),0,len(arr)-1)
            maxwidth=max(maxwidth,(arr[bounds[1]]-arr[bounds[0]])/2)
        return maxwidth
    width_at_2k=max(mcwidth(est[:,j,g,k]) for j in range(3) for g in range(2) for k in range(4))
    if width_at_2k>.025:
        for lo in range(2000,5000,250):results.append(tranche(lo,lo+250))
    est=np.concatenate([x[0] for x in results]);diag=np.concatenate([x[1] for x in results]);dims=np.concatenate([x[2] for x in results])
    nrep=len(est)
    qs=[.025,.05,.25,.50,.75,.95,.975]
    def summary(vals,point):
        values=vals[np.isfinite(vals)]
        return dict(point=point,valid=len(values),invalid=nrep-len(values),mean=values.mean(),sd=values.std(ddof=1),**{f'q{p*100:g}':z for p,z in zip(qs,np.quantile(values,qs))},fraction_same_sign=np.mean(np.sign(values)==np.sign(point)),mc_endpoint_halfwidth=mcwidth(values))
    tables=[]; paired=[]
    plain=MEASURES+['abs_signed_minus_global','abs_unit_minus_global','abs_signed_minus_metabolic','abs_unit_minus_metabolic']
    def extend(arr):
        arr2=np.concatenate([arr,np.stack([abs(arr[...,k])-abs(arr[...,m]) for k,m in [(2,0),(3,0),(2,1),(3,1)]],axis=-1)],axis=-1)
        arr2[...,2,:]=arr2[...,0,:]-arr2[...,1,:]
        return arr2
    est=extend(est);obs=extend(endpoints(observed))
    for j,arm in enumerate(ARMS):
        for g,group in enumerate(groupnames):
            for k,measure in enumerate(plain):
                tables.append(dict(branch=arm,group=group,measure=measure,**summary(est[:,j,g,k],obs[g,k])))
                if j:paired.append(dict(branch=arm,group=group,measure=measure,**summary(est[:,j,g,k]-est[:,0,g,k],0.)))
    pd.DataFrame(tables).to_csv(dest/'correlations_summary.csv',index=False)
    pd.DataFrame(paired).drop(columns='fraction_same_sign').to_csv(dest/'paired_refit_minus_fixed.csv',index=False)
    drows=[dict(diagnostic=k,**summary(diag[:,j],baseline[j])) for j,k in enumerate(fields)]
    pd.DataFrame(drows).to_csv(dest/'axis_summary.csv',index=False)
    pd.DataFrame(dims,columns=dimnames).assign(total=np.sum(dims,axis=1),replicate=np.arange(nrep)).to_csv(dest/'dimensions.csv.gz',index=False)
    pd.DataFrame(diag,columns=fields).assign(replicate=np.arange(nrep)).to_csv(dest/'loadings_draws.csv.gz',index=False)
    pd.DataFrame(est.reshape(nrep,-1),columns=['__'.join([a,g,m]) for a in ARMS for g in groupnames for m in plain]).rename_axis('replicate').to_csv(dest/'correlation_draws.csv.gz')
    qa=dict(seed=SEED,bootstrap_draws=nrep,pilot_seconds=pilot_time,total_seconds=time.perf_counter()-start,primary_endpoint_mc_criterion=.025,mc_width_at_2000=width_at_2k,mc_width_final=max(r['mc_endpoint_halfwidth'] for r in tables if r['group'] in ['P','C'] and r['measure'] in MEASURES),original=observed.tolist(),min_stratum=min(map(len,strata)),strata=len(strata),n_total=168,linked=[63,56],conditional_on='processed Hallmark scores',median_cosine=float(np.nanmedian(diag[:,fields.index('cosine_PC1')])),swap_fraction=float(np.nanmean(diag[:,fields.index('best_reference_PC1_match')]>1)),near_degenerate_rate=float(np.nanmean(diag[:,fields.index('relative_gap')]<.10)),ambiguous_cosine_fraction=float(np.nanmean(diag[:,fields.index('cosine_PC1')]<.70)),largest_baseline_error=max(np.max(np.abs(v-fixed)) for v in f),numpy=np.__version__,scipy=scipy.__version__,python=sys.version)
    (dest/'qa.json').write_text(json.dumps(qa,indent=2))
    print(json.dumps(qa))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('project',type=Path);p.add_argument('output',type=Path);args=p.parse_args()
    run(args.project,args.output)

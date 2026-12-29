"""Supplementary Analysis A3. Run from this package with --scratch pointing to local archived runs."""
import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import pandas as pd
import scipy
from scipy.special import expit
from scipy.spatial.distance import pdist
from numpy.linalg import lstsq
from threadpoolctl import threadpool_info

ROOT=Path(__file__).resolve().parents[1]
CFG=json.loads((ROOT/'config/a3.json').read_text(encoding='utf8'))
TABLE=ROOT/'tables'
QA=ROOT/'verification'
AUDIT='20261128T160258022577Z_BioMapAI_geometric_source_audit_v001'
GEO='20261129T153625178842Z_BioMapAI_systems_geometry_v001'
QU={
    'creatinine':'Creatinine','bun':'Urea Nitrogen (BUN)','egfr_original_1':'eGFR non-African American',
    'egfr_original_2':'eGFR African American','sed_rate':'Sed Rate','crp':'C-Reactive Protein'}
FIXED_THREE={'succinate','fumarate','malate'}
B6={'pyridoxal','pyridoxate'}

def digest(p):
    with p.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def write_csv(rows,name):
    pd.DataFrame(rows).to_csv(TABLE/(name+'.csv'),index=False)

def checkclose(a,b):
    np.testing.assert_allclose(a,b,atol=3e-9,rtol=2e-8)

def inputs(scratch):
    base=scratch/'runs'/AUDIT/'results'
    geo=scratch/'runs'/GEO/'results'
    raw=scratch/'biomap_geometry_phase1_20261128'
    paths={
      'chem':next(raw.glob('QC-norm Data Common wImp*.csv')),
      'clin':base/'clinical_individual_all_sources.csv.gz','quest':base/'quest_clinical_chemistry_by_visit.csv.gz'}
    for kind in ('QC957','QC957sub'):
        for name in ('axes_eigenvalues.json','block80_scores.npz','loadings.npz'):
            paths[kind+'/'+name]=geo/kind/name
    hashes={k:{'path':p.relative_to(scratch).as_posix(),'sha256':digest(p)} for k,p in paths.items()}
    check_chem='3dfec370f89732019ee797c5a7e53afbe99731efb68af728cd9283d1eafe5e55'
    assert hashes['chem']['sha256']==check_chem
    assert hashes['clin']['sha256']=='8daecf1cbd0821d6cf873909d5fca188a7087497670653e2ec8948f8548f2cd3'
    (QA/'inputs.json').write_text(json.dumps(hashes,indent=2))
    with np.load(paths['QC957/block80_scores.npz']) as saved:
        ids=saved['ids']
    meta=pd.read_csv(paths['clin'],index_col='visit_key')
    quest=pd.read_csv(paths['quest'],index_col='visit_key')
    assert meta.index.is_unique and quest.index.is_unique
    meta=meta.loc[meta.timepoints.eq('tp1')].join(quest)
    assert meta.sample_id_tp1.is_unique
    meta=meta.reset_index().set_index('sample_id_tp1').loc[ids]
    meta['P']=meta.study_ptorhc.eq('MECFS')
    meta['female']=meta.gender.map({'Male':0.,'Female':1.})
    assert meta.P.sum()==136 and (~meta.P).sum()==79 and len(set(ids))==215
    for short,source in QU.items():
        meta[short]=meta['Quest__'+source]
        assert meta[short].dropna().between(0,1).all()
    chem=pd.read_csv(paths['chem'],index_col='CHEMICAL_NAME')
    assert chem.index.is_unique and len(chem)==957 and meta.visit_key.is_unique
    values=chem.loc[:,meta.visit_key].T
    assert np.isfinite(values).all().all() and values.min().min()>0
    z=np.log2(values)
    sd=z.std(ddof=1); z=(z.loc[:,sd>1e-12]-z.mean()[sd>1e-12])/sd[sd>1e-12]
    assert len(z.columns)==955
    blocks={}
    for kind in ('QC957','QC957sub'):
        dictionary=json.loads(paths[kind+'/axes_eigenvalues.json'].read_text())
        with np.load(paths[kind+'/block80_scores.npz']) as sc, np.load(paths[kind+'/loadings.npz']) as load:
            assert np.array_equal(sc['ids'],ids)
            for key,system,names,ev in dictionary:
                if kind=='QC957sub' and system not in CFG['subfamilies']:
                    continue
                mat=z[names].to_numpy()
                V=load[key].T
                score=mat@V
                checkclose(score,sc[key]);checkclose(V.T@V,np.eye(V.shape[1]))
                blocks[system]=(names,mat,V)
    assert len(blocks)==14
    return meta,z,blocks

def availability(meta):
    descriptors={
    'age':('Baseline age','Years; author repository','C1 onward'),
    'female':('Sex','Deposited Female/Male category; indicator Female','C1 onward'),
    'bmi':('Body mass index','Repository BMI, not binned S1','C2/C4'),
    **{k:(label,'Quest baseline, transformed 0–1; original units not recovered',
            'C4 renal' if k=='creatinine' else 'C4 inflammation' if k=='crp' else 'Inventory only') for k,label in QU.items()},
    **{k:(k,'Deposited binary No/Yes','Descriptive; no exposed controls') for k in ('antibiotics','antivirals','antifungals','probiotics')},
    **{k:(k,'Diet frequency category 1–4','Descriptive; does not measure fasting or supplementation') for k in ('diet_meat','diet_sugar','diet_veg','diet_grains','diet_fruit')},
    'illness_duration':('Illness duration','Patients Short/Long; Control is a label','Patients only'),
    }
    rows=[]
    for k,(name,definition,role) in descriptors.items():
        for group,m in meta.groupby('study_ptorhc'):
            s=m[k].dropna();counts=s.value_counts();numeric=pd.api.types.is_numeric_dtype(s)
            rows.append(dict(covariate=name,field=k,source='Quest' if k in QU else 'BioMapAI metadata',definition=definition,
                     role=role,group=group,total=len(m),available=len(s),missing=len(m)-len(s),distinct=s.nunique(),
                     minimum=s.min() if numeric else np.nan,maximum=s.max() if numeric else np.nan,
                     at_minimum=(s==s.min()).sum() if numeric else np.nan,at_maximum=(s==s.max()).sum() if numeric else np.nan,
                     most_frequent_fraction=counts.max()/len(s),categories=' | '.join(map(str,sorted(s.unique()))) if s.nunique()<=5 else ''))
    for field,reason in {'site':'No participant-level site in linked baseline metadata','batch':'Individual analytical batch unresolved in D134 source audit',
    'collection_conditions':'No linked individual collection time or protocol covariate','fasting':'No linked fasting status',
    'supplementation':'No linked vitamin B5/B6 dose or timing; probiotic indicator available','physical_activity':'RAND-36 function is not directly measured physical activity'}.items():
        for group,m in meta.groupby('study_ptorhc'):
            rows.append(dict(covariate=field,field=field,source='Audited clinical/Quest sources',definition=reason,role='Not evaluable',group=group,total=len(m),available=np.nan,missing=np.nan))
    write_csv(rows,'A3_covariate_inventory')

def propensity(x,g):
    # Standardised predictors and intercept, unpenalised logistic maximum likelihood.
    v=(x-x.mean(0))/x.std(0,ddof=1)
    design=np.column_stack([np.ones(len(g)),v])
    beta=np.zeros(design.shape[1])
    for iteration in range(100):
        e=expit(design@beta)
        score=design.T@(g-e)
        if np.max(abs(score))<3e-10:
            break
        H=design.T@((e*(1-e))[:,None]*design)
        if np.linalg.cond(H)>1e12:
            raise ValueError('Propensity model singular')
        beta+=np.linalg.solve(H,score)
    else: raise ValueError('Propensity failed to converge')
    return e,np.where(g,1-e,e)

def diagnostics(tag,x,g,cols):
    e,raw=propensity(x,g)
    bounds=(max(e[g].min(),e[~g].min()),min(e[g].max(),e[~g].max()))
    rows=[];std=[]
    for j,name in enumerate(cols):
        p=x[g,j];c=x[~g,j];den=np.sqrt((p.var(ddof=1)+c.var(ddof=1))/2)
        wmd=np.average(p,weights=raw[g])-np.average(c,weights=raw[~g])
        std.append(dict(model=tag,covariate=name,SMD_before=(p.mean()-c.mean())/den,SMD_after=wmd/den))
    passed=all(abs(r['SMD_after'])<CFG['support']['max_after_abs_smd'] for r in std)
    for lab,mask in [('P',g),('C',~g)]:
        a=e[mask];w=raw[mask]/raw[mask].sum();neff=1/(w@w)
        inside=(a>=bounds[0])&(a<=bounds[1])
        threshold=CFG['support']
        passed=bool(passed and inside.mean()>=threshold['min_fraction_empirical_intersection'] and neff>=max(threshold['min_ess_each'],threshold['min_ess_fraction_each']*len(w)) and w.max()<=threshold['max_weight_share'])
        q=np.quantile(a,[0,.05,.25,.5,.75,.95,1])
        rows.append(dict(model=tag,group=lab,n=len(w),effective_n=neff,ps_min=q[0],ps_q05=q[1],ps_q25=q[2],ps_median=q[3],ps_q75=q[4],ps_q95=q[5],ps_max=q[6],overlap_low=bounds[0],overlap_high=bounds[1],n_outside_range=(~inside).sum(),inside_fraction=inside.mean(),weight_raw_min=raw[mask].min(),weight_raw_max=raw[mask].max(),max_normalized_weight=w.max(),n_trimmed=0))
    for r in rows:r['support_pass']=passed
    return raw,rows,std,passed

def groupvar(x,g,w):
    def within(mask):
        a=x[mask]
        if w is None:return a.var(0,ddof=1)
        v=w[mask]/w[mask].sum()
        return v@((a-v@a)**2)/(1-v@v)
    return within(g),within(~g)

def newbasis(a):
    scale=a.std(0,ddof=1)
    if (scale<=CFG['eps_sd']).any(): raise ValueError('Zero adjusted coordinate scale')
    u=(a-a.mean(0))/scale
    _,s,v=np.linalg.svd(u,full_matrices=False)
    energy=s*s
    k=np.searchsorted(np.cumsum(energy)/energy.sum(),CFG['threshold'])+1
    return u,v[:k].T

def evaluate(rows,attr,model,branch,system,names,z,V,g,w=None):
    scores=z if V is None else z@V
    p,c=groupvar(scores,g,w)
    dsP=2*p.sum();dsC=2*c.sum();net=dsP-dsC
    key=dict(model=model,branch=branch,system=system)
    out=dict(**key,n_P=int(g.sum()),n_C=int((~g).sum()),ess_P=1/np.sum((w[g]/w[g].sum())**2) if w is not None else int(g.sum()),ess_C=1/np.sum((w[~g]/w[~g].sum())**2) if w is not None else int((~g).sum()),features=len(names),dimensions=scores.shape[1],rms_P=np.sqrt(dsP),rms_C=np.sqrt(dsC),ratio=np.sqrt(dsP/dsC),net_RMS2=net)
    if system in CFG['primary']:
        recon=scores if V is None else scores@V.T
        pv,cv=groupvar(recon,g,w);delta=2*(pv-cv)
        checkclose(net,delta.sum())
        denom_ok=abs(net)>1e-10*(dsP+dsC)
        shares=100*delta/net if denom_ok else np.full(len(delta),np.nan)
        for name,pv1,cv1,d1,s1 in zip(names,pv,cv,delta,shares):
            attr.append(dict(**key,analyte=name,var_P=pv1,var_C=cv1,delta_RMS2=d1,signed_percent=s1))
        out['fixed_three_share']=sum(shares[j] for j,v in enumerate(names) if v in FIXED_THREE) if FIXED_THREE.issubset(names) else np.nan
        for name in B6:
            if name in names:out[name+'_share']=shares[names.index(name)]
    rows.append(out)

def fit_residual(z,g,x):
    design=np.column_stack([np.ones(len(g)),g,x])
    beta,_,rank,_=lstsq(design,z,rcond=None)
    assert rank==design.shape[1]
    resid=z-design@beta
    # The covariate-only subtraction differs by a within-group constant.
    adjusted=z-x@beta[2:]
    for mask in (g,~g): checkclose(resid[mask].var(0,ddof=1),adjusted[mask].var(0,ddof=1))
    return resid

def main(scratch):
    t=time.time()
    meta,z,blocks=inputs(scratch);availability(meta)
    gfull=meta.P.to_numpy(); rows=[];attr=[];diag=[];smd=[]; plans=[]; checkpoints=[]
    for k,(names,a,V) in blocks.items():
        evaluate(rows,attr,'C0','full_fixed',k,names,a,V,gfull)
        if k in CFG['primary']:
            rms2=np.mean(pdist((a@V)[gfull])**2)
            checkclose(rows[-1]['rms_P']**2,rms2)
    observed=pd.DataFrame(rows).set_index('system')
    reference_dir = Path(os.environ["D138_BASELINE_AGGREGATES"])
    reference = pd.read_csv(reference_dir / "familias_y_subfamilias.csv")
    reference = reference[reference.context.isin(["QC957", "QC957sub"])].copy()
    reference["system"] = reference.representation.str.removeprefix("system/")
    reference = reference.set_index("system")
    for system in ("Energy", "Cofactors and Vitamins", "TCA Cycle", "Vitamin B6 Metabolism",
                   "Pantothenate and CoA Metabolism", "Nicotinate and Nicotinamide Metabolism"):
        checkclose(observed.at[system, "ratio"], reference.at[system, "ratio"])
    chemicals = pd.read_csv(reference_dir / "metabolites_projected.csv")
    energy = chemicals[chemicals.family.eq("Energy")].set_index("axis")
    trio = energy.loc[["succinate", "fumarate", "malate"], "signed_fraction"]
    checkclose(observed.at["Energy", "fixed_three_share"], 100 * trio.sum())
    for tag,cols in CFG['models'].items():
        use=meta[cols].notna().all(axis=1).to_numpy()
        x=meta.loc[use,cols].to_numpy(float);g=gfull[use]
        w,d,s,valid=diagnostics(tag,x,g,cols)
        diag.extend(d);smd.extend(s); plans.append(dict(model=tag,n_P=g.sum(),n_C=(~g).sum(),excluded_P=gfull.sum()-g.sum(),excluded_C=(~gfull).sum()-(~g).sum(),weighted_supported=valid))
        for k,(names,a,V) in blocks.items():
            orig=a[use];res=fit_residual(orig,g,x)
            evaluate(rows,attr,tag,'complete_fixed',k,names,orig,V,g)
            evaluate(rows,attr,tag,'residual_original_no_PCA',k,names,res,None,g)
            evaluate(rows,attr,tag,'complete_original_no_PCA',k,names,orig,None,g)
            evaluate(rows,attr,tag,'residual_fixed',k,names,res,V,g)
            adj,vnew=newbasis(res)
            evaluate(rows,attr,tag,'residual_refit',k,names,adj,vnew,g)
            s0,v0=newbasis(orig)
            evaluate(rows,attr,tag,'complete_refit',k,names,s0,v0,g)
            if valid:
                evaluate(rows,attr,tag,'overlap_fixed',k,names,orig,V,g,w)
                evaluate(rows,attr,tag,'overlap_original_no_PCA',k,names,orig,None,g,w)
        checkpoints.append(tag)
    write_csv(rows,'A3_dispersion');write_csv(attr,'A3_signed_analytes')
    write_csv(diag,'A3_overlap_support');write_csv(smd,'A3_balance_SMD');write_csv(plans,'A3_model_coverage')
    tab=pd.DataFrame(rows);summary=[]
    for tag in CFG['models']:
        for k in blocks:
            cells=tab[(tab.model==tag)&(tab.system==k)].set_index('branch')
            record=dict(model=tag,system=k,full_cohort_RMS=observed.at[k,'ratio'],complete_case_RMS=cells.at['complete_fixed','ratio'],
                        adjusted_fixed_RMS=cells.at['residual_fixed','ratio'],adjusted_refit_RMS=cells.at['residual_refit','ratio'],
                        balanced_RMS=cells.at['overlap_fixed','ratio'] if 'overlap_fixed' in cells.index else np.nan,
                        n_P=cells.at['complete_fixed','n_P'],n_C=cells.at['complete_fixed','n_C'],
                        effective_n_P=cells.at['overlap_fixed','ess_P'] if 'overlap_fixed' in cells.index else np.nan,
                        effective_n_C=cells.at['overlap_fixed','ess_C'] if 'overlap_fixed' in cells.index else np.nan)
            summary.append(record)
    write_csv(summary,'A3_summary')
    (QA/'checks.json').write_text(json.dumps(dict(baseline_reference_ratios_pass=True,scores_reproduced=True,eligibility=955,groups=[136,79],pair_identity_checked=True,signed_decompositions_checked=True,within_group_translation_checked=True,model_checkpoints=checkpoints,packages=dict(numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),runtime=sys.version,platform=platform.platform(),blas=threadpool_info(),analysis_elapsed_s=time.time()-t),indent=2))
    return meta,blocks,diag

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--scratch',type=Path,required=True)
    main(parser.parse_args().scratch)

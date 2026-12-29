"""Stratified donor resampling geometry in processed BioMapAI; no raw preprocessing."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import zipfile
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

WORK=Path(__file__).resolve().parent
OUT=WORK/"tables"
OUT.mkdir(exist_ok=True)
RAW=Path(os.environ.get("D138_BIO_INPUTS",WORK/"inputs"))
PROJECT=Path(os.environ.get("D138_ROOT",Path.cwd()))
REPO=Path(os.environ["D138_BASELINE_AGGREGATES"]).resolve().parent
ROOT_RUN=Path(os.environ.get("D138_D137_RUN",WORK/"prior_run"))
FAMILY=["Cofactors and Vitamins","Energy"]
SUB=["TCA Cycle","Vitamin B6 Metabolism","Pantothenate and CoA Metabolism","Nicotinate and Nicotinamide Metabolism"]
TRIO=["succinate","fumarate","malate"]
COF=["pyridoxal","pyridoxate","pantothenate"]
MODES=("fixed80","refit_B1","refit_B2","raw_original_scaling","raw_refit_scaling")
SEED=13826001
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def load():
    verified=json.loads((REPO/"docs/retention_provenance.json").read_text())["input_sha256"]
    paths=[RAW/"metadata.csv",next(RAW.glob("QC-norm*")),RAW/"omics.zip"]
    hashes={p.name:sha(p) for p in paths}
    for k,v in hashes.items():assert verified[k]==v,k
    meta=pd.read_csv(paths[0],index_col=0)
    q=pd.read_csv(paths[1]).set_index("CHEMICAL_NAME")
    with zipfile.ZipFile(paths[2]) as z:
        norm=pd.read_csv(z.open("Omics_Dataset/Metabolomics.csv"),index_col=0).T
    m=meta.loc[norm.index]
    keys=m[m.timepoints.eq("tp1")].sort_values("sample_id_tp1")
    ids=keys.index
    labels=keys.study_ptorhc.eq("MECFS").to_numpy()
    assert keys.sample_id_tp1.is_unique and (labels.sum(),(~labels).sum())==(136,79)
    ctx={"QC957":q[ids].T,"QC730":q.loc[norm.columns,ids].T,"ZIP730":norm.loc[ids]}
    # All three matrices use exactly the same original locations and donor order.
    for name,X in ctx.items():
        assert np.array_equal(X.index,ids) and X.columns.is_unique
        ctx[name]=np.log2(X).set_axis(keys.sample_id_tp1)
        assert np.isfinite(ctx[name]).all().all()
    names=q.SUPER_PATHWAY.fillna("Unannotated")
    subs=q.SUB_PATHWAY.fillna("Unannotated")
    assert (len(ctx["QC957"].columns),len(norm.columns))==(957,730)
    (OUT/"input_provenance.json").write_text(json.dumps(dict(sha256=hashes,baseline_group_sizes=[136,79],ordered_donor_list_sha256=hashlib.sha256("\n".join(keys.sample_id_tp1.map(str)).encode()).hexdigest(),parent_run=ROOT_RUN.name),indent=2))
    return ctx,names,subs,labels
def groups(X,names,subs,include):
    supernames=names.loc[X.columns]
    subnames=subs.loc[X.columns]
    return {name:X.loc[:,(supernames if name in set(supernames) else subnames).eq(name)] for name in include}

def standardized(X,w):
    """Weighted sample SD treating donor multiplicities as repeated observations."""
    n=w.sum()
    m=w@X/n
    raw=X-m
    sd=np.sqrt(w@(raw*raw)/(n-1))
    good=sd>1e-12
    return raw[:,good]/sd[good], good

def group_variances(Y,wp,wc):
    def within(w):
        n=w.sum()
        return w@(Y*Y)/(n-1) - (w@Y)**2/(n*(n-1))
    return np.maximum(0,within(wp)),np.maximum(0,within(wc))

def basis(Z,w):
    """Return eigenvalues and positive-rank right axes. Use the smaller Gram matrix."""
    B=np.ascontiguousarray(Z*np.sqrt(w[:,None]))
    if B.shape[1]>B.shape[0]:
        e,U=eigh(B@B.T,driver="evd",check_finite=False)
        keep=e>max(B.shape)*np.finfo(float).eps*max(e[-1],1)
        e=e[keep][::-1];U=U[:,keep][:,::-1]
        axes=(B.T@U)/np.sqrt(e)
    else:
        e,V=eigh(B.T@B,driver="evd",check_finite=False)
        keep=e>max(B.shape)*np.finfo(float).eps*max(e[-1],1)
        e=e[keep][::-1];axes=V[:,keep][:,::-1]
    return e,axes
def n_pc(e,t):
    return min(len(e),1+np.searchsorted(np.cumsum(e)/np.sum(e),t))
def summarize(Y,wp,wc,V=None):
    """Squared RMS distances and optional reconstructed chemical contributions."""
    vp,vc=group_variances(Y,wp,wc)
    dp,dc=2*vp.sum(),2*vc.sum()
    if V is None:return dp,dc,None
    reconstructed=Y@V.T
    a,b=group_variances(reconstructed,wp,wc)
    delta=2*(a-b)
    assert np.isclose(delta.sum(),dp-dc,atol=2e-8,rtol=2e-10)
    return dp,dc,delta

def a1(ctx,names,subs,labels):
    wp=labels.astype(float);wc=1-wp
    systems=FAMILY+SUB
    frames=[]
    originals={}
    for name,X in ctx.items():
        frames.append((name,X))
    common=[c for c in ctx["QC957"].columns if c in ctx["QC730"].columns and c in ctx["ZIP730"].columns]
    frames.append(("QC957_common730",ctx["QC957"].loc[:,common]))
    summary=[];records=[]; rankstats=[];coverage=[]
    for context,X in frames:
        for family,block in groups(X,names,subs,systems).items():
            assert not block.empty, (context,family)
            Z,ok=standardized(block.to_numpy(),wp+wc)
            features=block.columns[ok].to_numpy()
            e,axis=basis(Z,wp+wc)
            a3=[int(np.flatnonzero(features==s)[0]) for s in TRIO if s in features]
            snapshots={}
            for method,cut in [("No PCA",None),("PCA70",.70),("PCA80",.80),("PCA90",.90),("Full-rank PCA",1.)]:
                k=Z.shape[1] if cut is None else (len(e) if cut==1 else n_pc(e,cut))
                V=np.eye(Z.shape[1]) if cut is None else axis[:,:k]
                Y=Z@V
                dp,dc,delta=summarize(Y,wp,wc,V)
                net=dp-dc
                shares=np.divide(100*delta,net,out=np.full_like(delta,np.nan),where=abs(net)>1e-12)
                score=pd.Series(shares,index=features); dd=pd.Series(delta,index=features)
                snapshots[method]=(score,dd)
                sumabs=np.abs(delta).sum()
                summary.append(dict(context=context,system=family,representation=method,features=len(features),dimension=k,patients=int(wp.sum()),controls=int(wc.sum()),P_D2=dp,C_D2=dc,ratio=np.sqrt(dp/dc),net_delta=net,fixed_trio_share=shares[a3].sum() if len(a3)==3 else np.nan,cancellation=1-abs(net)/sumabs if sumabs else np.nan,below_1pct=abs(net)<.01*dc,below_5pct=abs(net)<.05*dc,top3_net=" | ".join(score.nlargest(3).index),top3_absolute=" | ".join(dd.abs().nlargest(3).index)))
                for chem,d,share in zip(features,delta,shares):
                    records.append(dict(context=context,system=family,representation=method,chemical=chem,delta_signed=d,delta_abs=abs(d),net_delta=net,share_pct=share,rank_signed=score.rank(ascending=False)[chem],rank_absolute=dd.abs().rank(ascending=False)[chem]))
            base,raw=snapshots["PCA80"];ref,rawref=snapshots["No PCA"]
            np.testing.assert_allclose(snapshots["Full-rank PCA"][1],rawref,atol=1e-10,rtol=1e-10)
            for method,(s,dd) in snapshots.items():
                for mode,a,b in [("net_fraction",base,s),("unsigned_magnitude",raw.abs(),dd.abs())]:
                    rankstats.append(dict(context=context,system=family,representation=method,ranking=mode,rho=spearmanr(a,b).statistic if len(s)>1 and np.ptp(a)>0 and np.ptp(b)>0 else np.nan,top3_overlap=len(set(a.nlargest(3).index)&set(b.nlargest(3).index)) if len(s)>=3 else np.nan,top5_overlap=len(set(a.nlargest(5).index)&set(b.nlargest(5).index)) if len(s)>=5 else np.nan))
            for i in range(len(records)-5*len(features),len(records)):
                rr=records[i];chem=rr['chemical'];rr.update(sign_preserved_vs80=bool(np.sign(rr['delta_signed'])==np.sign(raw[chem])),share_pp_vs80=rr['share_pct']-base[chem])
            for c in features:coverage.append([context,family,c])
    summ=pd.DataFrame(summary);details=pd.DataFrame(records)
    historical=pd.read_csv(REPO/"aggregates/metabolites_projected.csv")
    check=details.query("context=='QC957' and representation=='PCA80'").merge(historical,left_on=["system","chemical"],right_on=["family","axis"])
    assert len(check)==41
    np.testing.assert_allclose(check.delta_signed,check.delta_pair_squared,atol=1e-10)
    ret=pd.read_csv(REPO/"aggregates/family_retention.csv").replace({"Original standardised":"No PCA","Block PCA 70%":"PCA70","Block PCA 80%":"PCA80","Block PCA 90%":"PCA90"})
    ref=summ.merge(ret,left_on=["context","system","representation"],right_on=["context","family","representation"])
    assert len(ref)==24
    np.testing.assert_allclose(ref.ratio_x,ref.ratio_y,atol=1e-11)
    for df,n in ((summ,"A1_representations"),(details,"A1_chemicals"),(pd.DataFrame(rankstats),"A1_ranking"),(pd.DataFrame(coverage,columns=["context","system","chemical"]),"A1_coverage")):df.to_csv(OUT/(n+".csv"),index=False)
    return summ

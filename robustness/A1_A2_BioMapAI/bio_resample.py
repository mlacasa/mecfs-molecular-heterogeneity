"""Paired baseline donor bootstrap B1/B2, conditional and unprojected comparators."""
from bio_geometry import *
from scipy.stats import binom
import time
import warnings
from collections import Counter

def initialize(ctx,names,subs,g):
    X=ctx["QC957"];slist=sorted(names.loc[X.columns].unique())
    systems=slist+SUB
    blocks=[]
    for family,block in groups(X,names,subs,systems).items():
        vals=np.ascontiguousarray(block.to_numpy())
        Z,valid=standardized(vals,np.ones(len(g)))
        vals=np.ascontiguousarray(vals[:,valid]); features=block.columns[valid].to_numpy()
        e,V=basis(Z,np.ones(len(g))); k=n_pc(e,.80); v=V[:,:k]
        targets=(list(features) if family=="Energy" else [z for z in COF if z in features] if family==FAMILY[0] else [])
        tidx=np.array([list(features).index(t) for t in targets],int)
        blocks.append(dict(name=family,X=vals,Z=Z,Y=np.ascontiguousarray(Z@v),basis=v,features=features,targets=targets,tidx=tidx,k=k))
    assert len(slist)==10 and sum(len(b["features"]) for b in blocks[:10])==955 and sum(b["k"] for b in blocks[:10])==207
    return blocks,systems
def target_deltas(Y,V,wp,wc):
    if not len(V):return np.empty(0)
    a,b=group_variances(Y@V.T,wp,wc)
    return 2*(a-b)
def measure_block(b,wp,wc):
    i=np.flatnonzero(wp+wc);pw=wp[i];cw=wc[i];w=pw+cw
    X=b["X"][i];Y0=b["Y"][i];Z0=b["Z"][i];t=b["tidx"];k0=b["k"]
    Z,ok=standardized(X,w); e,V=basis(Z,w) if ok.any() else (np.array([]),np.empty((0,0)))
    # Only original eligible features can participate. Preserve missingness for a dropped target.
    tvalid=ok[t];nidx=ok.cumsum()[t[tvalid]]-1
    k2=n_pc(e,.8) if len(e) else 0
    union=max(min(k0,len(e)),k2)
    Y=np.ascontiguousarray(Z@V[:,:union])
    ap,ac=group_variances(Y,pw,cw)
    zp,zc=group_variances(Z,pw,cw)
    fp,fc=group_variances(Y0,pw,cw)
    op,oc=group_variances(Z0,pw,cw)
    out=[]
    for m,k in zip(MODES,(k0,k0,k2,b["X"].shape[1],ok.sum())):
        d=np.full(len(t),np.nan)
        if m=="fixed80":
            p=2*fp.sum();c=2*fc.sum(); d=target_deltas(Y0,b["basis"][t],pw,cw)
        elif m in ('refit_B1','refit_B2') and (k>len(e) or k==0):
            p=c=np.nan
        elif m.startswith("refit"):
            p=2*ap[:k].sum();c=2*ac[:k].sum()
            d[tvalid]=target_deltas(Y[:,:k],V[nidx,:k],pw,cw)
        elif m=="raw_original_scaling":
            p=2*op.sum(); c=2*oc.sum();d=2*(op[t]-oc[t])
        else:
            p=2*zp.sum(); c=2*zc.sum();d[tvalid]=2*(zp[nidx]-zc[nidx])
        out.append((p,c,k,len(e),ok.sum(),*d))
    return out

def run(reps,seed,label):
    ctx,names,subs,group=load(); blocks,systems=initialize(ctx,names,subs,group)
    modes=len(MODES); groups_n=len(systems)
    base_comp=["P_D2","C_D2","components","refit_rank","refit_eligible"]
    compound=[name for block in blocks for name in block["targets"]]
    assert len(compound)==12 and len(set(compound))==len(compound)
    out=np.full((reps+1,modes,groups_n,5+len(compound)),np.nan)
    rng=np.random.default_rng(seed)
    pp=np.flatnonzero(group);cc=np.flatnonzero(~group)
    counts=np.zeros((reps+1,len(group)),dtype=np.int16)
    counts[0]=1
    for ri in range(1,reps+1):
        counts[ri,pp]=rng.multinomial(len(pp),np.ones(len(pp))/len(pp))
        counts[ri,cc]=rng.multinomial(len(cc),np.ones(len(cc))/len(cc))
    assert (counts[:,pp].sum(axis=1)==136).all() and (counts[:,cc].sum(axis=1)==79).all()
    coords=[np.array(list(range(5))+[5+compound.index(n) for n in b['targets']]) for b in blocks]
    start=time.perf_counter()
    for ri in range(reps+1):
        w=counts[ri].astype(float);wp=w*group;wc=w*(~group)
        for j,b in enumerate(blocks):
            result=np.array(measure_block(b,wp,wc))
            out[ri,:,j,:][:,coords[j]]=result
        if ri>0 and ri%200==0:print(label,ri,"/",reps,round(time.perf_counter()-start,1),"sec",flush=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        assert np.isfinite(out[0,:,:,:5]).all()
    for m in (1,2):
        np.testing.assert_allclose(out[0,0,:,:2],out[0,m,:,:2],rtol=1e-11)
    expected=pd.read_csv(REPO/'aggregates/source_T2_dispersion.csv')["RMS ratio"].to_numpy()
    refs=[FAMILY[0],SUB[1],SUB[2],SUB[3],FAMILY[1],SUB[0]]
    ratio0=np.sqrt(out[0,0,:,0]/out[0,0,:,1])
    np.testing.assert_allclose([ratio0[systems.index(i)] for i in refs],expected,atol=1e-10)
    whole=out[0,0,:10,:2].sum(axis=0)
    archived = pd.read_csv(REPO / "aggregates/donor_resampling.csv")
    combined = archived.query("context=='QC957' and system=='ALL'").ratio.item()
    np.testing.assert_allclose(np.sqrt(whole[0]/whole[1]), combined, atol=1e-10)
    np.savez_compressed(OUT/(label+"_bio_replicates.npz"),values=out,systems=np.array(systems),metrics=np.array(base_comp+["delta__"+n for n in compound]),modes=np.array(MODES))
    # Exact donor multiplicities remain in local scratch only.
    np.savez_compressed(WORK/(label+"_private_weights.npz"),counts=counts)
    print(label, "finished, seconds", round(time.perf_counter()-start,1),flush=True)
    return out,systems,compound
def mc_check(out,systems,compound):
    """95% binomial order-statistic interval around q.05/q.95. Predetermined trigger."""
    arr=out[1:,2]; p,c=arr[:,:,0],arr[:,:,1];res=[]
    cidx=systems.index(FAMILY[0]);eidx=systems.index("Energy")
    with np.errstate(divide="ignore",invalid="ignore"):
        candidates={f'{s}: RMS ratio':np.sqrt(p[:,idx]/c[:,idx]) for s,idx in [(FAMILY[0],cidx),("Energy",eidx)]}
        candidates["energy: fixed-three share"]=100*arr[:,eidx,[5+compound.index(s) for s in TRIO]].sum(axis=1)/(p[:,eidx]-c[:,eidx])
        candidates["combined: RMS ratio"]=np.sqrt(p[:,:10].sum(1)/c[:,:10].sum(1))
    for name,series in candidates.items():
        x=np.sort(series[np.isfinite(series)]);n=len(x);spread=np.diff(np.quantile(x,[.05,.95]))[0]
        for q in (.05,.95):
            lo=max(0,int(binom.ppf(.025,n,q))-1);hi=min(n-1,int(binom.ppf(.975,n,q)))
            width=(x[hi]-x[lo])/spread if spread>0 else 0
            res.append([name,q,n,x[lo],x[hi],width,width>.15])
    return pd.DataFrame(res,columns=['estimand','quantile','valid','MC_low','MC_high','fraction_of_P05_P95_span','extend_above_0_15'])
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['a1','pilot','main']);args=parser.parse_args()
    with threadpool_limits(limits=1):
        if args.stage=='a1':
            ctx,names,subs,g=load();a1(ctx,names,subs,g)
        elif args.stage=='pilot':run(50,SEED-1,'A2_pilot50')
        else:
            data,s,c=run(2000,SEED,'A2_main2000');criteria=mc_check(data,s,c);criteria.to_csv(OUT/'A2_MC_2000.csv',index=False)
            selected=2000
            if criteria.extend_above_0_15.any():
                extra,s2,c2=run(3000,SEED+1,'A2_extension3000')
                assert s==s2 and c==c2
                selected=5000;criteria=mc_check(np.concatenate((data,extra[1:])),s,c);criteria.to_csv(OUT/'A2_MC_5000.csv',index=False)
            (OUT/'A2_n.json').write_text(json.dumps({'draws':selected,'main_seed':SEED,'pilot_seed':SEED-1,'extension_seed':SEED+1,'Monte_Carlo_trigger':'95% binomial order-statistic width for a 5th or 95th percentile exceeds 15% of P5–P95 span in a primary QC957 B2 estimand.'},indent=2))

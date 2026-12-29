"""Recover 300 conditional bootstrap replicates from archived scores and historical RNG."""
from bio_geometry import *
D=ROOT_RUN/"results"
obs=pd.read_csv(D/"donor_resampling.csv.gz").set_index(["context","system"])
pro=pd.read_csv(D/"profiles.csv.gz").query("representation=='block80'")
rows=[];summary=[];files=[D/"donor_resampling.csv.gz",D/"profiles.csv.gz",ROOT_RUN/"code_snapshot/diagnostics.py"]
for name in ("QC957","QC957sub"):
    base=D/name;zs=base/"block80_scores.npz";js=base/"axes_eigenvalues.json";files.extend([js,zs])
    z=np.load(zs);blocks=json.loads(js.read_text());meta=pro[pro.context==name].set_index("donor")
    ids=z["ids"];g=meta.loc[ids].group.eq("P").to_numpy()
    rng=np.random.default_rng(291126)
    draw=[rng.multinomial(sel.sum(),np.repeat(1/sel.sum(),sel.sum()),size=300) for sel in (g,~g)]
    series=[(family,z[k]) for k,family,_,_ in blocks]
    if name=='QC957':series.insert(0,("ALL",np.column_stack([z[k] for k,*_ in blocks])))
    for s,X in series:
        if name=='QC957sub' and s not in SUB:continue
        var=[]
        for mask,mul in zip((g,~g),draw):
            x=X[mask];n=mask.sum();var.append(np.maximum(0,(mul@(x*x).sum(axis=1)-(mul@x)**2@np.ones(x.shape[1])/n)/(n-1)))
        rat=np.sqrt(var[0]/var[1]);med=np.quantile(rat,[.05,.5,.95]);ref=obs.loc[(name,s),["resample_p05","resample_median","resample_p95"]].to_numpy(float)
        np.testing.assert_allclose(med,ref,atol=1e-12,rtol=0)
        rows.extend([[name,s,i+1,r] for i,r in enumerate(rat)])
        summary.append([name,s,len(rat),*med,max(abs(med-ref))])
assert len(summary)==15 and len(rows)==4500
pd.DataFrame(rows,columns=["context","system","replicate","ratio"]).to_csv(OUT/"A2_historical_fixed300_recovered.csv.gz",index=False)
pd.DataFrame(summary,columns=["context","system","n","p05","median","p95","max_absolute_error_vs_archive"]).to_csv(OUT/"A2_historical_fixed300_checks.csv",index=False)
(OUT/"A2_historical_fixed300_sources.json").write_text(json.dumps({str(p.relative_to(ROOT_RUN)):sha(p) for p in files},indent=2))

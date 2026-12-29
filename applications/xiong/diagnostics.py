"""Secondary checks conditional on the saved projection. Run after run.py."""
from pathlib import Path
import sys,json,hashlib,zipfile
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist,squareform
from threadpoolctl import threadpool_limits
from geometry import orient
from data_d137 import sha

def main(work):
    out=work/'results';ds=json.loads((work/'run.json').read_text())['dataset']
    profiles=pd.read_csv(out/'profiles.csv.gz').query("representation=='block80'")
    rows=[];pairs=[];examples=[];lev=[];between=[]
    for name,tab in profiles.groupby('context'):
        loc=out/name;z=np.load(loc/'block80_scores.npz');ids=z['ids'];g=tab.set_index('donor').loc[ids].group.eq('P').values
        blocks=json.loads((loc/'axes_eigenvalues.json').read_text());keys=[key for key,*_ in blocks]
        rng=np.random.default_rng(291126)
        boot=[rng.multinomial(sel.sum(),np.repeat(1/sel.sum(),sel.sum()),size=300) for sel in (g,~g)]
        joined=np.column_stack([z[k] for k in keys])
        for label,x in [('ALL',joined)]+[(k,z[key]) for key,k,_,_ in blocks]:
            est=[];draws=[]
            for sel,weights in zip((g,~g),boot):
                a=x[sel];n=len(a)
                est.append(a.var(0,ddof=1).sum())
                variance=(weights@(a*a).sum(1)-np.square(weights@a).sum(1)/n)/(n-1)
                draws.append(np.maximum(0,variance))
            valid=draws[1]>1e-12
            if not est[1]:continue
            ratio=np.sqrt(est[0]/est[1]);quant=np.quantile(np.sqrt(draws[0][valid]/draws[1][valid]),[.05,.5,.95]) if valid.any() else [np.nan]*3
            rows.append([name,label,g.sum(),(~g).sum(),ratio,*quant,valid.sum()])
            r,u=orient(x,x[~g].mean(0))
            for origin,center in [('controls',x[~g].mean(0)),('pooled',x.mean(0))]:
                rr,uu=orient(x,center);ang=np.degrees(np.arccos(np.clip(uu@uu.T,-1,1)))
                for typ,a,b in [('PP',g,g),('CC',~g,~g),('PC',g,~g)]:
                    sel=ang[np.ix_(a,b)]
                    ar=sel.ravel() if typ=='PC' else sel[np.triu_indices(a.sum(),1)]
                    vals=ar[np.isfinite(ar)];hist,edges=np.histogram(vals,bins=np.linspace(0,180,37))
                    # Histogram includes all valid pairs; undefined angles counted separately.
                    for j,total in enumerate(hist):pairs.append([name,label,origin,typ,edges[j],edges[j+1],total,len(ar),len(vals)])
            if label=='ALL':
                for a,b in [(g,~g),(g,g),(~g,~g)]:
                    delta=x[a].mean(0)-x[b].mean(0);between.append([name,'P' if a[0]==g[0] else 'C','P' if b[0]==g[0] else 'C',np.linalg.norm(delta)])
            for donor,rad in zip(ids,r):lev.append([name,label,donor,rad,np.mean(r[~g]<=rad)])
            # One descriptive example among cases with radii within 5% of one another.
            i,j=np.triu_indices(g.sum(),1);rad=r[g];co=np.sum(u[g][i]*u[g][j],axis=1);ok=np.isfinite(co)&(np.abs(rad[i]-rad[j])<=.05*np.maximum(rad[i],rad[j]))
            if ok.any():
                pick=np.flatnonzero(ok)[np.argmin(co[ok])]
                examples.append([name,label,ids[g][i[pick]],ids[g][j[pick]],rad[i[pick]],rad[j[pick]],np.degrees(np.arccos(np.clip(co[pick],-1,1))),ok.sum()])
        if ds!='BioMapAI':
            # Full interindividual distances in joint primary space and its block layout.
            np.savez_compressed(loc/'primary_pairs.npz',ids=ids,groups=g,**{k:pdist(z[k]) for k in keys},ALL=pdist(joined))
    def save(rows,columns,n):pd.DataFrame(rows,columns=columns.split()).to_csv(out/(n+'.csv.gz'),index=False)
    save(rows,'context system P C ratio resample_p05 resample_median resample_p95 valid_draws','donor_resampling')
    save(pairs,'context system origin pair angle_low angle_high count all_pairs valid_pairs','angular_distribution')
    save(examples,'context system case_a case_b radius_a radius_b angle candidate_pairs','similar_radius_examples')
    save(lev,'context system donor radius control_ecdf_in_sample','reference_percentiles')
    if ds=='GSE293840':
        old=next(work.parent.glob('*_GSE293840_mean_preparation_v001'))
        p=old/'results/primary_TMM_coverage.csv'
        if not p.exists():raise FileNotFoundError(p)
        (out/'hallmark_coverage.csv').write_bytes(p.read_bytes())
        (out/'coverage_provenance.json').write_text(json.dumps({'path':str(p),'sha256':sha(p)}))
    if ds=='BioMapAI':
        raw=work.parent.parent/'biomap_geometry_phase1_20261128'
        z=zipfile.ZipFile(raw/'BioMapAI_commit.zip')
        def read(n):return pd.read_csv(z.open(next(i for i in z.namelist() if i.endswith('/'+n))),index_col=0)
        src=pd.read_csv(out/'PCoA_reproduction.csv.gz')
        meta=read('Metadata_061523.csv');iq=[];br=[]
        for _,s in src.iterrows():
            x=read(s.source);x=x if s.modality=='Clinical' else x.T
            sd=x.std();x=(x-x.mean())/sd.where(sd>0)
            for (grp,visit),m in meta.loc[x.index].groupby(['study_ptorhc','timepoints']):
                frame=x.loc[m.index];iq.append([s.modality,grp,visit,len(m),sd.gt(0).sum(),(frame.quantile(.75)-frame.quantile(.25)).median()])
            d=np.load(out/'PCoA'/(s.modality+'_dist.npz'))['distances'];g=meta.loc[x.index].study_ptorhc.eq('MECFS').values
            br.append([s.modality,np.nanmax(d),np.mean(d[np.triu_indices(len(d),1)]>1),np.nanmedian(d[np.ix_(g,~g)]),np.nanmedian(d[np.ix_(g,g)][np.triu_indices(g.sum(),1)]),np.nanmedian(d[np.ix_(~g,~g)][np.triu_indices((~g).sum(),1)])])
        save(iq,'modality group visit n nonconstant_axes median_standardized_IQR','IQR_standardized')
        save(br,'modality maximum fraction_above_one PC_median PP_median CC_median','Bray_summary')
    (out/'secondary_checks.json').write_text(json.dumps({'seed':291126,'draws':300,'scope':'conditional on fitted baseline projections; resampling donors within group, not calibrated intervals','distribution':'five-degree bins over all defined angles. Pairs share donors.'}))
if __name__=='__main__':
    with threadpool_limits(limits=1):main(Path(sys.argv[1]))

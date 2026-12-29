"""Secondary donor-level diagnostics prompted by the initial D137 comparisons."""
from pathlib import Path
import json,sys,zipfile,re
import numpy as np,pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits
from scipy.spatial.distance import pdist,squareform,cdist
from geometry import cor,orient
from data_d137 import data,sha

def adjust(a,b,cov):
    M=np.column_stack([np.ones(len(a)),cov])
    if len(a)<=M.shape[1]+2 or not np.ptp(a) or not np.ptp(b):return np.nan
    R=np.column_stack([rankdata(a),rankdata(b)]);E=R-M@np.linalg.lstsq(M,R,rcond=None)[0]
    return np.corrcoef(E.T)[0,1] if np.min(E.std(0))>1e-10 else np.nan

def main(work):
    out=work/'results';ds=json.loads((work/'run.json').read_text())['dataset']
    ctx,g,cs,base=data(ds,work.parent.parent,out)
    pp=pd.read_csv(out/'paired_profiles.csv.gz') if ds!='GSE293840' else None
    clinical=[];proj=[];stab=[];manifest={}
    if ds=='GSE214283':
        parent=next(work.parent.glob('*_GSE214283_geometric_pilot_v001'))
        orig=next((parent/'inputs').glob('*profiles_clinical*'))
        pinned=json.loads((parent/'results/scientific_input_manifest.json').read_text())
        assert sha(orig)==next(r['sha256'] for r in pinned if r['staged']==orig.name)
        meta=pd.read_csv(orig)
        measures=['gh_binned','mfi20_total_binned','mecfs_duration_binned','pem_max_delta_binned']
        cl=meta[['donor','sex']+measures].drop_duplicates().set_index('donor')
        assert cl.index.is_unique
    if ds=='BioMapAI':
        raw=work.parent.parent/'biomap_geometry_phase1_20261128'
        for arc in [raw/'BioMapAI_commit.zip',next((work.parent.parent/'geom_D134').glob('*MOESM4_ESM.zip'))]:
            zz=zipfile.ZipFile(arc);manifest[arc.name]=[i for i in zz.namelist() if re.search(r'heart.?rate|systol|diastol|orthostat|lean.?test|DANA',i,re.I)]
        (out/'physiology_file_search.json').write_text(json.dumps(manifest,indent=2))
    for name,(x,y,labs) in ctx.items():
        if name not in ['Immune','Quest','QC957sub','QC957','QC730','ZIP730','Species','KEGG'] and ds=='BioMapAI':continue
        loc=out/name;z=np.load(loc/'block80_scores.npz');loading=np.load(loc/'loadings.npz')
        rows=json.loads((loc/'axes_eigenvalues.json').read_text());groups=g.loc[x.index].values
        j=[];k2=[];files={};s=x.std();s[:]=1 if name in ['KEGG','Species'] else s
        v=(x-x.mean())/s;vv=(y-x.mean())/s if y is not None else None
        for key,block,axes,e in rows:
            w=loading[key];b=v[axes].values@w.T;assert np.allclose(b,z[key],atol=1e-8)
            j.append(b)
            if vv is not None:
                b2=vv[axes].values@w.T;k2.append(b2);files[key]=b2
                ia=x.index.intersection(y.index);i=x.index.get_indexer(ia);h=y.index.get_indexer(ia)
                if len(axes)>1:
                    from scipy.linalg import subspace_angles
                    for gg in [True,False]:
                        idx=g.loc[ia].eq(gg).values;a1=v.loc[ia[idx],axes].values;a2=vv.loc[ia[idx],axes].values
                        aa=a1-a1.mean(0);bb=a2-a2.mean(0);_,s1,w1=np.linalg.svd(aa,full_matrices=False);_,s2,w2=np.linalg.svd(bb,full_matrices=False)
                        n=min(len(w),np.sum(s1>1e-8),np.sum(s2>1e-8))
                        if n:
                            ang=np.degrees(subspace_angles(w1[:n].T,w2[:n].T));stab.append([name,block,'P' if gg else 'C',len(aa),n,np.median(ang),max(ang)])
        if vv is not None:
            np.savez_compressed(loc/'block80_followup.npz',ids=np.array(y.index,dtype=str),**files)
        if pp is None:continue
        sub=pp[(pp.context==name)&(pp.representation.str.startswith('system/')|pp.representation.isin(['block80','original','global']))]
        for (rep,group),fr in sub.groupby(['representation','group']):
            fr=fr.set_index('donor')
            for visit,r in [('tp1','baseline_radius'),('tp2','followup_radius')]:
                if ds=='BioMapAI':
                    cov=pd.get_dummies(base.loc[fr.index,['age','gender','illness_duration']],columns=['gender','illness_duration'],drop_first=True,dtype=float)
                    scores=cs[visit]
                else:
                    cov=pd.get_dummies(cl.loc[fr.index,['sex']],drop_first=True,dtype=float)
                    scores=cl[measures].apply(pd.to_numeric,errors='coerce')
                for c in scores:
                    f=pd.concat([fr[r],scores[c],cov],axis=1,join='inner').dropna()
                    if len(f)<4:continue
                    a,b=f.iloc[:,:2].values.T
                    clinical.append([name,rep,group,visit,c,len(f),cor(a,b),adjust(a,b,f.iloc[:,2:].values)])
    pd.DataFrame(clinical,columns='context representation group visit scale n rho partial_rank_r'.split()).to_csv(out/'clinical_adjusted.csv.gz',index=False)
    pd.DataFrame(stab,columns='context system group paired k median_principal_angle_deg largest_angle_deg'.split()).to_csv(out/'basis_stability.csv.gz',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=1):main(Path(sys.argv[1]))

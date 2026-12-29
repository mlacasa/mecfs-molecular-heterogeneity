"""Read pinned public tables, validate visit/donor identity and record axis disposition."""
from pathlib import Path
import hashlib, json, zipfile,sys
import numpy as np
import pandas as pd

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def load(raw,clinical):
    with zipfile.ZipFile(raw/'omics.zip') as z:
        def tab(n):
            v=pd.read_csv(z.open('Omics_Dataset/'+n),index_col=0)
            assert v.index.is_unique and v.columns.is_unique and np.isfinite(v.to_numpy(float)).all(),n
            return v
        zipmet=tab('Metabolomics.csv')
        immune=tab('Immune.csv');quest=tab('Quest_Lab_Measurement.csv')
    qc=pd.read_csv(next(raw.glob('QC-norm*'))).set_index('CHEMICAL_NAME')[zipmet.columns]
    assert qc.index.is_unique and np.isfinite(qc.values).all() and (qc.values>0).all() and (zipmet.values>0).all()
    matrices={'QC957':np.log2(qc.T),'QC730':np.log2(qc.loc[zipmet.index].T),'ZIP730':np.log2(zipmet.T),'Immune':immune.T,'Quest':quest.T}
    meta=pd.read_csv(raw/'metadata.csv',index_col=0)
    ct=pd.read_csv(clinical,index_col='visit_key')
    for col in ['sample_id_tp1','timepoints','study_ptorhc','gender','illness_duration','age']:
        pd.testing.assert_series_equal(ct.loc[meta.index,col],meta[col],check_names=False,check_dtype=False)
    assert meta.index.is_unique and ct.index.is_unique and not meta.duplicated(['sample_id_tp1','timepoints']).any()
    assert (meta.groupby('sample_id_tp1')[['study_ptorhc','gender','illness_duration']].nunique()==1).all().all()
    meta['function']=ct['S1__RAND36.Physical Functioning/Daily Activity']
    assert meta.function.dropna().between(0,1).all()
    meta=meta.rename(columns={'sample_id_tp1':'donor','study_ptorhc':'group'})
    baseline=meta[meta.timepoints=='tp1'].set_index('donor')
    visits={}
    for name,frame in matrices.items():
        m=meta.loc[frame.index]; visits[name]={}
        for t in ['tp1','tp2']:
            mask=m.timepoints==t;v=frame.loc[mask].copy();v.index=m.loc[mask,'donor']
            assert v.index.is_unique
            visits[name][t]=v.sort_index()
    return baseline,visits

def audit(raw,clinical,out):
    out.mkdir(parents=True,exist_ok=True);b,visits=load(raw,clinical)
    r=[];axes=[];eligible={};ret=[]
    for key,table in visits.items():
        t1,t2=table.values();matched=t1.index.intersection(t2.index)
        for grp in ['MECFS','Control']:
            ii=b.index[b.group==grp];base=t1.index.intersection(ii);pairs=matched.intersection(ii)
            complete=b.loc[pairs,['function','age','gender','illness_duration']].dropna().index
            if grp=='MECFS':eligible[key]=set(complete)
            r.append([key,grp,len(base),len(pairs),len(complete),t1.shape[1]])
            for returned,ids in [(True,pairs),(False,base.difference(pairs))]:
                sub=b.loc[ids];ret.append([key,grp,returned,len(sub),sub.function.count(),sub.function.median(),sub.age.median(),(sub.gender=='Female').sum(),(sub.illness_duration=='Long').sum()])
        for axis in t1.columns:
            axes.append([key,axis,t1[axis].min(),t1[axis].max(),t1[axis].std(),t1[axis].nunique(),t2[axis].nunique()])
    pd.DataFrame(r,columns=['representation','group','baseline','paired','paired_clinically_complete','features']).to_csv(out/'availability.csv',index=False)
    pd.DataFrame(axes,columns=['representation','axis','min_baseline','max_baseline','sd_baseline','distinct_baseline','distinct_followup']).to_csv(out/'axes.csv',index=False)
    pd.DataFrame(ret,columns=['representation','group','returned','n','function_available','function_median','age_median','women','long_duration']).to_csv(out/'retention.csv',index=False)
    (out/'audit.json').write_text(json.dumps({'scope':'D135 descriptive processed tables only','complete_common_patients':len(set.intersection(*eligible.values())),'sha256':{p.name:digest(p) for p in [clinical,raw/'metadata.csv',raw/'omics.zip',next(raw.glob('QC-norm*'))]},'units':{'QC':'log2 positive relative intensities','Immune':'published mixed cytometry features, standardize each marker; no shared unit','Quest':'published 0-1 transformed profiles, original concentrations unavailable'},'issues':'Upstream handling and chronology incompletely documented; pooled processing cannot be undone.'},indent=2),encoding='utf8')
if __name__=='__main__':audit(*map(Path,sys.argv[1:]))

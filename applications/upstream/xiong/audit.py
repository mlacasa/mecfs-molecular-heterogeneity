"""D134. Source audit of processed molecular data and clinical tables; values are kept in source units."""
import argparse, hashlib, json, re, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd

def sha(f):
    with Path(f).open('rb') as stream: return hashlib.file_digest(stream,'sha256').hexdigest()

def excel_sheet(path):
    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(path) as z:
        strings=[''.join(el.itertext()) for el in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
        rows=[]
        for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//x:sheetData/x:row',ns):
            cells=[None]*32
            for cell in row.findall('x:c',ns):
                letters=re.match('[A-Z]+',cell.attrib['r'])[0];j=0
                for ch in letters:j=j*26+ord(ch)-64
                v=cell.findtext('x:v',namespaces=ns)
                if v is not None and j<=32: cells[j-1]=strings[int(v)] if cell.get('t')=='s' else v
            rows.append(cells)
    h=next(i for i,r in enumerate(rows) if r[1]=='sample_id_tp1')
    return pd.DataFrame(rows[h+1:],columns=['visit_key',*rows[h][1:]]).set_index('visit_key')

def main(raw,supp,out):
    out.mkdir(exist_ok=True,parents=True)
    z=zipfile.ZipFile(raw/'omics.zip')
    met=pd.read_csv(z.open('Omics_Dataset/Metabolomics.csv'),index_col=0)
    origin=next(raw.glob('QC-norm*')); q=pd.read_csv(origin).set_index('CHEMICAL_NAME')
    m=q.loc[met.index,met.columns]
    a=m.to_numpy();b=met.to_numpy();diff=np.abs(a-b)>1e-6;floor=a==a.min(1)[:,None]
    assert diff.sum()==2980 and np.all(floor[diff]) and (b[diff]>a[diff]).all()
    full=q.loc[:,met.columns]; assert full.shape==(957,414) and full.index.is_unique and met.columns.is_unique
    nfloor=full.eq(full.min(axis=1),axis=0).sum(axis=1)
    assert np.array_equal(nfloor.to_numpy()/414<0.10,q.index.isin(met.index))
    features=pd.DataFrame({'n_at_minimum':nfloor,'fraction_at_minimum':nfloor/414,'retained730':q.index.isin(met.index),'superpathway':q.SUPER_PATHWAY,'platform':q.PLATFORM})
    features['changed_cells']=pd.Series(diff.sum(1),index=met.index)
    features.to_csv(out/'audit_957_features.csv')
    i,j=np.where(diff);delta=pd.DataFrame({'metabolite':met.index[i],'visit_key':met.columns[j],'qc_value':a[i,j],'zip_value':b[i,j],'difference':b[i,j]-a[i,j]})
    delta.to_csv(out/'all_2980_discrepancies.csv.gz',index=False)
    meta=pd.read_csv(raw/'metadata.csv',index_col=0);score=pd.read_csv(raw/'score.csv',index_col=0)
    mini=pd.read_csv(z.open('Omics_Dataset/Metadata.csv'),index_col=0)
    s1=excel_sheet(supp)
    assert meta.index.is_unique and score.index.is_unique and s1.index.is_unique and set(s1.index)==set(meta.index)==set(mini.index)
    for col in ['sample_id_tp1','timepoints','study_ptorhc','illness_duration']:
        assert s1[col].reindex(meta.index).equals(meta[col]) or (s1.loc[meta.index,col].values==meta[col].values).all()
    joined=meta.join(score.add_prefix('repo__')).join(s1.add_prefix('S1__'))
    joined.index.name='visit_key';joined.to_csv(out/'clinical_individual_all_sources.csv.gz')
    cross=[]
    for name,repo_name in zip(s1.columns[-12:],score.columns,strict=True):
        x=pd.to_numeric(s1[name],errors='coerce'); y=score[repo_name].reindex(x.index)
        ok=x.notna()&y.notna();difference=(x-y).abs()
        for g,keys in [('all',x.index),*[(g,r.index) for g,r in meta.groupby('study_ptorhc')]]:
            u=x.loc[keys];v=y.loc[keys];valid=ok.loc[keys]
            cross.append(dict(field=name,repo_field=repo_name,group=g,n_S1=u.count(),n_repo=v.count(),both=int(valid.sum()),only_S1=int((u.notna()&v.isna()).sum()),only_repo=int((u.isna()&v.notna()).sum()),different_gt_1e6=int((difference.loc[keys]>1e-6).sum()),S1_min=u.min(),S1_max=u.max(),repo_min=v.min(),repo_max=v.max(),S1_unique=u.nunique(),repo_unique=v.nunique()))
    pd.DataFrame(cross).to_csv(out/'clinical_scores_concordance.csv',index=False)
    fields=[]
    for c in joined:
        for (group,visit),g in joined.groupby(['study_ptorhc','timepoints']):
            v=g[c].dropna();fields.append([c,group,visit,len(g),len(v),v.nunique()])
    pd.DataFrame(fields,columns=['field','group','visit','eligible','recorded','distinct']).to_csv(out/'clinical_all_fields_availability.csv',index=False)
    qclinical=joined.join(pd.read_csv(z.open('Omics_Dataset/Quest_Lab_Measurement.csv'),index_col=0).T.add_prefix('Quest__'))
    qclinical.filter(regex='^Quest__').to_csv(out/'quest_clinical_chemistry_by_visit.csv.gz')
    diag=meta.loc[met.columns,'study_ptorhc'];time=meta.loc[met.columns,'timepoints']
    mask=pd.DataFrame(diff.T,index=met.columns,columns=met.index)
    pd.DataFrame({'visit_key':met.columns,'diagnosis':diag,'visit':time,'changed':mask.sum(axis=1).values}).to_csv(out/'metabolic_missingness_by_visit.csv',index=False)
    canonical={'raw_QC':sha(origin),'repo_omics':sha(raw/'omics.zip'),'scores':sha(raw/'score.csv'),'metadata':sha(raw/'metadata.csv'),'publisher_S1':sha(supp)}
    summary=dict(hashes=canonical,finite_positive_957=bool(np.isfinite(full).all().all() and full.min().min()>0),finite_positive_730=bool(np.isfinite(b).all() and b.min()>0),n_changed=int(diff.sum()),all_changed_were_min=bool(floor[diff].all()),unchanged_min=int((floor&~diff).sum()),rows_changed=int(diff.any(1).sum()),excluded_min_count=int(nfloor[~q.index.isin(met.index)].min()),retained_max_count=int(nfloor[q.index.isin(met.index)].max()),threshold_reproduces_selection=True,S1_visits=len(s1),repo_scores_visits=len(score),status='PASS_WITH_WARNINGS for descriptive geometry of published processed abundances; original missingness mask, replacement algorithm and individual run batch unresolved.')
    (out/'H1_H4_audit.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('raw',type=Path);p.add_argument('supplement',type=Path);p.add_argument('output',type=Path);a=p.parse_args();main(a.raw,a.supplement,a.output)

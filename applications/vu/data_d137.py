"""Load the previously verified donor-level tables. No participant ID inferred from a sample label."""
from pathlib import Path
import hashlib,json,re,zipfile,os
import numpy as np
import pandas as pd

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def data(ds,scratch,out):
    clinical={}
    files={}
    def check(p,h):
        files[str(p)]=sha(p)
        assert files[str(p)]==h,p
        return p
    def finish():
        (out/'input_hashes.json').write_text(json.dumps(files,indent=2))
    if ds!='BioMapAI':
        prior=next((scratch/'runs').glob('*_'+ds+'_geometric_pilot_v001'))
        sources=json.loads((prior/'results/scientific_input_manifest.json').read_text())
        def get(suffix):
            unique={x['staged']:x for x in sources if x['staged'].endswith(suffix)}
            hit,=unique.values()
            return pd.read_csv(check(prior/'inputs'/hit['staged'],hit['sha256']))
        location = Path(__file__).resolve().with_name('hallmark_2015.csv')
        if 'D138_BASELINE_AGGREGATES' in os.environ:
            base = Path(os.environ['D138_BASELINE_AGGREGATES']).resolve().parent
            location = base / 'applications' / location.parent.name / location.name
        catalog=pd.read_csv(location).set_index('pathway')
        cat=catalog.category
        if ds=='GSE293840':
            x=get('__scores__primary_TMM.csv').set_index('Unnamed: 0').T.sort_index()
            x=x.dropna(axis=1,how='all')
            groups=get('__analysis_metadata.csv').set_index('sample_id').phenotype.eq('MECFS')
            ctx={'plasma':(x,None,cat)}
            catalog['plasma_evaluable']=catalog.index.isin(x.columns)
        else:
            code='GSE214283_ssgsea_tie_average_v001__'
            meta=get(code+'analysis_metadata.csv')
            groups=meta[meta.visit=='D1'].set_index('donor').group.eq('case')
            scored=get(code+'scores_long.csv.gz').query("branch=='mask_main__CHIP'")
            disp=get(code+'disposition.csv').query("branch=='mask_main__CHIP'")
            disp.to_csv(out/'hallmark_coverage.csv',index=False)
            ctx={}
            for k,fr in scored.groupby('population'):
                def mat(v):
                    return fr[fr.visit==v].pivot(index='donor',columns='pathway',values='score').dropna(axis=1,how='all').sort_index()
                x,y=mat('D1'),mat('D2');assert set(x)==set(y)
                ctx[k]=(x,y[x.columns],cat)
                catalog[k+'_evaluable']=catalog.index.isin(x.columns)
        for x,_,_ in ctx.values(): assert not set(x)-set(cat.index)
        catalog.to_csv(out/'hallmark_dictionary.csv');finish()
        return ctx,groups,clinical,None
    raw=scratch/'biomap_geometry_phase1_20261128'
    prior=next((scratch/'runs').glob('*_BioMapAI_clinical_multimodal_audit_v001'))
    hashes=json.loads((prior/'results/audit.json').read_text())['sha256']
    clinic=next((scratch/'runs').glob('*_BioMapAI_geometric_source_audit_v001/results/clinical_individual_all_sources.csv.gz'))
    chem=next(raw.glob('QC-norm*'));paths=[raw/'metadata.csv',chem,raw/'omics.zip',clinic]
    for p in paths:check(p,hashes[p.name])
    meta=pd.read_csv(paths[0],index_col=0)
    cs=pd.read_csv(clinic,index_col='visit_key')
    def by_visit(x,t):
        m=meta.loc[x.index];idx=m.timepoints.eq(t);x=x.loc[idx].copy();x.index=m.loc[idx,'sample_id_tp1']
        assert x.index.is_unique
        return x.sort_index()
    cols=[c for c in cs if c.startswith(('S1__RAND','S1__DANA','S1__NLT','S1__PSQI','S1__GSRS'))]
    clinical={v:by_visit(cs[cols].apply(pd.to_numeric),v) for v in ('tp1','tp2')}
    b=meta[meta.timepoints=='tp1'].set_index('sample_id_tp1')
    group=b.study_ptorhc.eq('MECFS')
    ctx={}
    def add(name,frame,labels):
        ctx[name]=(by_visit(frame,'tp1'),by_visit(frame,'tp2'),pd.Series(labels,index=frame.columns,dtype=str))
    z=zipfile.ZipFile(raw/'omics.zip')
    def read(n):return pd.read_csv(z.open('Omics_Dataset/'+n+'.csv'),index_col=0).T
    m=read('Metabolomics');q=pd.read_csv(chem).set_index('CHEMICAL_NAME')
    for name,x in [('QC957',q[m.index].T),('QC730',q.loc[m.columns,m.index].T),('ZIP730',m)]:
        add(name,np.log2(x),q.SUPER_PATHWAY.reindex(x.columns).fillna('Unannotated'))
        if name=='QC957':add('QC957sub',np.log2(x),q.SUB_PATHWAY.reindex(x.columns).fillna('Unannotated'))
    x=read('Quest_Lab_Measurement')
    labels=['Lipids']*6+['Glucose']+['Renal']*4+['Electrolytes']*5+['Proteins']*4+['Liver']*4+['Thyroid','Inflammation','White cells']+['Red cells']*7+['Platelets']*2+['White cells']*10+['Vitamin B12','Inflammation']
    assert len(labels)==48 and x.columns[34]=='Platelet Count' and x.columns[-2]=='Vitamin B12'
    add('Quest',x,labels)
    x=read('Immune')
    def immune(k):
        u=k.upper();stage=re.search(r'\bD[016]\b',u)
        line=next((c for c in ('NONMAIT','MAIT','CD19','NK','CD4','CD8',' DN ','CD3') if c in u),'Other')
        return (stage.group() if stage else 'unstated')+'/'+line.strip()
    add('Immune',x,[immune(k) for k in x.columns])
    repo=raw/'BioMapAI_commit.zip';files[str(repo)]=sha(repo)
    with zipfile.ZipFile(repo) as rz:
        dec=pd.read_csv(rz.open(next(n for n in rz.namelist() if n.endswith('/KEGG_decode.csv')))).set_index('0')
    def ec(k):
        if k not in dec.index:return 'No EC assigned'
        vals=dec.loc[[k],'Orthology'].dropna().unique()
        codes={s for val in vals for s in re.findall(r'\[EC:([1-7])\.',val)}
        return 'EC '+codes.pop() if len(codes)==1 else 'Multiple or no EC'
    for name,table in [('Species','Specie Abundance'),('KEGG','KEGG')]:
        x=read(table);assert (x>=0).all().all() and x.sum(axis=1).min()>0
        labels=[k.split('_')[0] if name=='Species' else ec(k) for k in x.columns]
        rel=x.div(x.sum(axis=1),axis=0);add(name,np.sqrt(rel),labels)
        stats=pd.DataFrame({'total':x.sum(axis=1),'zero_fraction':x.eq(0).mean(axis=1),'richness':x.gt(0).sum(axis=1),'shannon':-(rel*np.log(rel.where(rel>0))).sum(axis=1)})
        stats.to_csv(out/(name+'_composition.csv'))
    for c in cols:
        frame=cs[[c]].dropna();add(c.split('__')[1].replace('/','_'),frame,[c])
    finish()
    return ctx,group,clinical,b

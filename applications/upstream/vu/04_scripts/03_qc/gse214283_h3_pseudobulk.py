"""D067 sparse integer aggregation and technical diagnostics; no disease models."""
import argparse, hashlib, importlib.metadata, json, shutil, sys, time
from pathlib import Path
from datetime import datetime, timezone
from contextlib import ExitStack
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr
import psutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from gse214283_label_rules import CORE, masks, boolean

PARENT='20261113T195155414536Z_GSE214283_cohort_annotation_v001'
OLD=['20261113T191953319599Z_GSE214283_annotation_pilot_v001',
     '20261113T193345902938Z_GSE214283_label_rules_check_v001']
MASKS=['main','without_intersection','without_union','without_platelet_signal','without_MT','without_union_platelet_MT']
SLUGS=['B','CD4T','CD8T','NK','Monocytes']

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
    return h.hexdigest()

def write(p,x):
    Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')

def decode(a):return np.asarray([v.decode() for v in a])

def align_cells(table,library,barcodes):
    keys=library+'|'+np.asarray(barcodes)
    assert table.cell_key.is_unique and len(set(keys))==len(keys)
    assert set(keys)==set(table.cell_key), 'Barcode mismatch'
    return table.set_index('cell_key').loc[keys].reset_index()

def saved_masks(table):
    x=table.copy()
    for column in ['doublet_intersection','doublet_union','platelet_signal_flag']:
        x[column]=boolean(x[column])
    return masks(x)

def aggregate_counts(matrix,table):
    """Return [population,mask,gene] integer counts and valid-mask metadata."""
    assert np.issubdtype(matrix.dtype,np.integer) and (matrix.data>=0).all()
    result=np.zeros((len(CORE),len(MASKS),matrix.shape[0]),dtype=np.int64)
    info=[]; mm=saved_masks(table)
    for i,pop in enumerate(CORE):
        base=boolean(table.candidate_core).fillna(False)&table.use_category.eq(pop)
        for j,name in enumerate(MASKS):
            mask=mm[name];valid=not mask.loc[base].isna().any()
            selected=np.asarray(base & mask.fillna(False),dtype=bool)
            if valid:result[i,j]=np.asarray(matrix[:,selected].sum(axis=1,dtype=np.int64)).ravel()
            info.append({'population':pop,'mask':name,'valid':bool(valid),'cells':int(selected.sum()) if valid else None,'UMI':int(result[i,j].sum()) if valid else None})
        for j in range(1,len(MASKS)):
            assert (result[i,j]<=result[i,0]).all()
    return result,info

def profile_metrics(v,main,ids,symbols,cell_umi):
    total=int(v.sum());base=int(main.sum())
    if not total or not base:return {}
    p=v/total;q=main/base;keep=(v+main)>0
    rho=float(spearmanr(v[keep],main[keep]).statistic) if keep.sum()>2 and np.std(v[keep])>0 and np.std(main[keep])>0 else None
    top=np.argsort(v)[-5:][::-1];uc=np.sort(cell_umi)[::-1]
    return {'umi_retained':total/base,'genes_detected':int((v>0).sum()),
        'TV':float(np.abs(p-q).sum()/2),'rank_correlation':rho,
        'cosine':float(np.dot(p,q)/(np.linalg.norm(p)*np.linalg.norm(q))),
        'globin_UMI_fraction':float(p[np.isin(symbols,['HBB','HBA1','HBA2'])].sum()),
        'platelet_UMI_fraction':float(p[np.isin(symbols,['PF4','PPBP'])].sum()),
        'MT_UMI_fraction':float(p[np.char.startswith(symbols,'MT-')].sum()),
        'top_gene_fraction':float(p[top[0]]),'top_gene_id':ids[top[0]],'top_gene_symbol':symbols[top[0]],
        'top5_gene_fraction':float(p[top].sum()),'top_cell_UMI_fraction':float(uc[0]/total),
        'top1pct_cells_UMI_fraction':float(uc[:max(1,int(np.ceil(len(uc)*.01)))].sum()/total)}

def prepare(w,root):
    prior=root/'06_results/runs'/PARENT
    manifest=json.loads((prior/'publication_manifest.json').read_text(encoding='utf-8'))
    expected={v['path']:v['sha256'] for v in manifest['files']}
    local=w.parent/PARENT
    deps=[]
    for name in ['review_donor_visits.csv','cohort_coverage.csv','cohort_libraries.csv','MANUAL_COHORT_REVIEW.json']:
        rel='results/'+name;source=local/rel;assert sha(source)==expected[rel]
        shutil.copyfile(source,w/'inputs'/name);assert sha(w/'inputs'/name)==expected[rel]
        deps.append({'canonical':(prior/rel).relative_to(root).as_posix(),'local':str(w/'inputs'/name),'sha256':expected[rel]})
    meta=pd.read_csv(w/'inputs/review_donor_visits.csv').sort_values('accession')
    assert len(meta)==116 and meta.accession.is_unique and not meta.duplicated(['donor','visit']).any()
    assert meta.donor.nunique()==58 and meta.groupby('donor').visit.apply(lambda v:set(v)=={'D1','D2'}).all()
    originals=json.loads((root/'02_metadata/harmonized/GSE214283/DATASET_MANIFEST.yaml').read_text(encoding='utf-8'))['original_files']
    by_gsm={Path(r['path']).name.split('_')[0]:r for r in originals};plan=[]
    for row in meta.itertuples():
        orig=by_gsm[row.accession]
        candidates=[w.parent/r/'inputs'/orig['path'] for r in [PARENT]+OLD]
        present=[p for p in candidates if p.exists()];assert len(present)==1,(row.accession,present)
        source=present[0];assert sha(source)==orig['sha256']
        rel='results/'+row.accession+'/cell_use_categories.csv.gz';labels=local/rel
        assert sha(labels)==expected[rel]
        target=w/'inputs'/row.accession/'cell_use_categories.csv.gz';target.parent.mkdir();shutil.copyfile(labels,target)
        assert sha(target)==expected[rel]
        plan.append({'library':row.accession,'donor':row.donor,'visit':row.visit,'matrix':str(source),'matrix_sha256':orig['sha256'],'labels':str(target),'labels_sha256':expected[rel]})
        deps.extend([{'canonical':orig['path'],'local':str(source),'sha256':orig['sha256'],'reuse_local_without_copy':True},
                     {'canonical':(prior/rel).relative_to(root).as_posix(),'local':str(target),'sha256':expected[rel]}])
    write(w/'results/DEPENDENCIES.json',{'parent':PARENT,'parent_manifest_sha256':sha(prior/'publication_manifest.json'),'inputs':deps})
    write(w/'results/PLAN.json',plan)
    write(w/'input_manifest.json',deps)
    write(w/'results/RESOURCE_BUDGET.json',{'host':__import__('socket').gethostname(),'available_RAM':psutil.virtual_memory().available,'free_disk':shutil.disk_usage(w).free,'incremental_disk_budget':40*1024**3,'cache_allowance_GiB':10,'scratch_results_temp_allowance_GiB':10,'existing_original_bytes':sum(x['size_bytes'] for x in originals),'existing_inputs_and_environment_already_in_used_disk':True,'no_new_original_copy_or_environment':True})
    params=json.loads((w/'parameters.yaml').read_text());params['analysis_parameters']={'parent':PARENT,'populations':CORE,'masks':MASKS,'coverage_cells':[25,50,100],'minimum_UMI':10000,'no_disease_tests':True,'no_new_label_fit':True,'QC_proportions_not_H4_normalization':True}
    write(w/'parameters.yaml',params)
    with (w/'session_info.txt').open('a',encoding='utf-8') as f:
        f.write('\nActual isolated H3 runtime: '+sys.version+'\n'+sys.executable+'\n')
        f.write(json.dumps({p:importlib.metadata.version(p) for p in ['numpy','pandas','scipy','h5py','matplotlib','psutil']},indent=2)+'\nNo R or new annotation/doublet models in this run.\n')
    return plan

def one_library(w,row,reference):
    gsm=row['library'];out=w/'results'/gsm
    assert not out.exists(),'Partial output requires review before retry'
    assert sha(row['matrix'])==row['matrix_sha256'] and sha(row['labels'])==row['labels_sha256']
    out.mkdir();t=time.perf_counter()
    with h5py.File(row['matrix'],'r') as f:
        g=f['matrix'];data=g['data'][:]
        assert np.issubdtype(data.dtype,np.integer) and (data>=0).all()
        x=sp.csc_matrix((data.astype(np.int64),g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:]))
        ids=decode(g['features/id'][:]);symbols=decode(g['features/name'][:]);barcodes=decode(g['barcodes'][:])
        assert set(decode(g['features/feature_type'][:]))=={'Gene Expression'}
    assert len(set(ids))==36601 and (x.data>=0).all()
    if reference is not None:assert np.array_equal(ids,reference[0]) and np.array_equal(symbols,reference[1])
    table=align_cells(pd.read_csv(row['labels']),gsm,barcodes)
    umi=np.asarray(x.sum(axis=0,dtype=np.int64)).ravel()
    assert np.array_equal(umi,table.n_umi.to_numpy(dtype=np.int64))
    counts,info=aggregate_counts(x,table);mm=saved_masks(table)
    for k,r in enumerate(info):
        i,j=divmod(k,len(MASKS));r.update(library=gsm,donor=row['donor'],visit=row['visit'])
        r['fraction_all_QC']=r['cells']/int(table.qc_provisional.sum()) if r['valid'] else None
        if r['valid'] and r['UMI']:
            keep=np.asarray((table.candidate_core&table.use_category.eq(CORE[i])&mm[MASKS[j]].fillna(False)),dtype=bool)
            assert r['UMI']==int(umi[keep].sum())
            r.update(profile_metrics(counts[i,j],counts[i,0],ids,symbols,umi[keep]))
        r['meets_coverage']=bool(r['valid'] and r['cells']>=50 and r['UMI']>=10000)
    np.savez_compressed(out/'counts.npz',counts=counts,valid=np.array([r['valid'] for r in info]).reshape(len(CORE),len(MASKS)))
    pd.DataFrame(info).to_csv(out/'metrics.csv',index=False)
    if reference is None:pd.DataFrame({'ensembl_id':ids,'symbol':symbols}).to_csv(w/'results/genes.csv',index=False)
    write(out/'COMPLETE.json',{'library':gsm,'seconds':time.perf_counter()-t,'input_cells':len(table),'input_UMI':int(umi.sum()),'files':{n:sha(out/n) for n in ['counts.npz','metrics.csv']}})
    return ids,symbols

def finish(w,plan):
    o=w/'results';meta=pd.read_csv(w/'inputs/review_donor_visits.csv');meta=meta.set_index('accession').loc[[r['library'] for r in plan]].reset_index()
    meta.to_csv(o/'libraries.csv',index=False);genes=pd.read_csv(o/'genes.csv')
    allmetrics=[];seconds=[]
    for r in plan:
        d=json.loads((o/r['library']/'COMPLETE.json').read_text())
        for n,h in d['files'].items():assert sha(o/r['library']/n)==h
        allmetrics.append(pd.read_csv(o/r['library']/'metrics.csv'));seconds.append(d['seconds'])
    z=pd.concat(allmetrics,ignore_index=True)
    old=pd.read_csv(w/'inputs/cohort_coverage.csv')
    match=z.merge(old,on=['library','population','mask'],suffixes=('','_H2'),validate='one_to_one')
    assert len(match)==3480 and match.cells.eq(match.cells_H2).all() and match.UMI.eq(match.UMI_H2).all()
    assert z.valid.all(),'Unavailable masks require explicit review before consolidation'
    z=z.merge(meta[['accession','group','sex','batch']],left_on='library',right_on='accession',validate='many_to_one').drop(columns='accession')
    z.to_csv(o/'pseudobulk_QC.csv',index=False)
    with ExitStack() as stack:
        files=[]
        for pop,slug in zip(CORE,SLUGS):
            f=stack.enter_context(h5py.File(o/f'pseudobulk_{slug}.h5','x'));files.append(f)
            f.attrs['population']=pop;f.attrs['scale']='original integer UMI sums; no H4 normalization';f.attrs['coverage_required']='Join pseudobulk_QC.csv by library/population/mask before inference'
            for name,values in [('ensembl_id',genes.ensembl_id),('symbol',genes.symbol),('library',meta.accession),('donor',meta.donor),('visit',meta.visit)]:f.create_dataset(name,data=values.to_numpy(dtype=object),dtype=h5py.string_dtype())
            for name in MASKS:f.create_dataset(name,shape=(116,len(genes)),dtype='int64',chunks=(1,len(genes)),compression='gzip',compression_opts=4)
            f.create_dataset('valid_masks',data=np.ones((116,len(MASKS)),dtype=bool));f.create_dataset('mask_order',data=np.array(MASKS,dtype=object),dtype=h5py.string_dtype())
        for k,r in enumerate(plan):
            with np.load(o/r['library']/'counts.npz') as a:counts=a['counts']
            for i,f in enumerate(files):
                for j,name in enumerate(MASKS):f[name][k]=counts[i,j]
        for pop,f in zip(CORE,files):
            for name in MASKS:assert np.array_equal(f[name][:].sum(axis=1),z[z.population.eq(pop)&z['mask'].eq(name)].set_index('library').loc[meta.accession,'UMI'].to_numpy())
    coverage=[]
    for cutoff in [25,50,100]:
        for (pop,mask,group),g in z.groupby(['population','mask','group']):
            paired=g.assign(pass_=g.valid&g.cells.ge(cutoff)&g.UMI.ge(10000)).groupby('donor').pass_.all()
            coverage.append({'population':pop,'mask':mask,'group':group,'min_cells':cutoff,'paired_donors':int(paired.sum()),'required':24 if group=='case' else 23})
    pd.DataFrame(coverage).to_csv(o/'paired_coverage.csv',index=False)
    qcols=['cells','UMI','genes_detected','umi_retained','TV','rank_correlation','globin_UMI_fraction','platelet_UMI_fraction','MT_UMI_fraction','top_gene_fraction','top_cell_UMI_fraction']
    z.groupby(['population','mask'])[qcols].agg(['min','median','max']).to_csv(o/'technical_ranges.csv')
    z.groupby(['group','visit','population','mask'])[qcols].median().to_csv(o/'technical_group_visit_medians.csv')
    z[z['mask'].ne('main')].sort_values('TV',ascending=False).head(30).to_csv(o/'largest_mask_changes.csv',index=False)
    assert meta[['group','sex','batch']].notna().all().all() and set(meta.sex)=={'M','F'}
    baseline=meta[meta.visit.eq('D1')];batch=pd.crosstab(baseline.batch,baseline.group);batch.to_csv(o/'batch_group_counts.csv')
    design=pd.concat([pd.Series(1,index=baseline.index,name='intercept'),baseline.group.eq('case').astype(int).rename('case'),baseline.sex.eq('M').astype(int).rename('male'),pd.get_dummies(baseline.batch,drop_first=True,dtype=int)],axis=1)
    rank=int(np.linalg.matrix_rank(design.to_numpy(dtype=float)))
    design.index=baseline.donor;design.to_csv(o/'candidate_baseline_design.csv')
    summary={'libraries':len(meta),'donors':meta.donor.nunique(),'genes':len(genes),'pseudobulks':len(z),'H2_coverage_exact_match':True,'all_main_and_sensitivity_50_10000_pass':bool(z.meets_coverage.all()),'paired_batches_constant':bool(meta.groupby('donor').batch.nunique().eq(1).all()),'batch_count':int(meta.batch.nunique()),'baseline_design_columns':len(design.columns),'baseline_design_rank':rank,'baseline_design_residual_df':len(baseline)-rank,'baseline_design_condition_number':float(np.linalg.cond(design.to_numpy(dtype=float))),'single_group_batches':int((batch==0).any(axis=1).sum()),'aggregation_seconds_sum':sum(seconds),'H3_approved_automatically':False,'disease_tests':False,'H4_normalization':False}
    write(o/'COMPUTE_REVIEW.json',summary)
    fig,axs=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    strict=z[z['mask'].eq(MASKS[-1])];main=z[z['mask'].eq('main')]
    for ax,(frame,key,title) in zip(axs.flat,[(strict,'umi_retained','UMI retained: joint mask'),(strict,'TV','Profile change: total variation'),(strict,'rank_correlation','Gene rank correlation'),(main,'globin_UMI_fraction','Globin UMI fraction: main'),(main,'platelet_UMI_fraction','PF4/PPBP UMI fraction: main'),(main,'MT_UMI_fraction','Mitochondrial UMI fraction: main')]):
        ax.boxplot([frame[frame.population.eq(pop)][key].dropna() for pop in CORE],tick_labels=SLUGS);ax.set_title(title);ax.tick_params(axis='x',rotation=25)
    fig.savefig(o/'technical_profiles.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,5),layout='constrained');batch.plot.bar(ax=ax);ax.set_title('Baseline donor counts by author batch; no disease model');ax.set_ylabel('Donors');fig.savefig(o/'batch_balance.png',dpi=150);plt.close(fig)
    print(json.dumps(summary,indent=2),flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('workspace',type=Path);p.add_argument('project',type=Path);a=p.parse_args();w=a.workspace;root=a.project
    run=json.loads((w/'run.json').read_text(encoding='utf-8'));assert run['scientific_gate']['gate']=='H3' and not run['git_dirty']
    assert psutil.virtual_memory().available>=8*1024**3 and shutil.disk_usage(w).free>=40*1024**3
    assert not (w/'results/PLAN.json').exists(),'No automatic restart: review partial run first'
    plan=prepare(w,root);reference=None;start=time.perf_counter()
    for n,row in enumerate(plan,1):
        assert psutil.virtual_memory().available>=8*1024**3 and shutil.disk_usage(w).free>=30*1024**3
        reference=one_library(w,row,reference)
        write(w/'results/PROGRESS.json',{'state':'RUNNING','completed_libraries':n,'elapsed_seconds':time.perf_counter()-start})
        if n%8==0 or n==116:print(f'Aggregated {n}/116 libraries',flush=True)
    finish(w,plan)
    write(w/'results/PROGRESS.json',{'state':'COMPLETE_PENDING_REVIEW','completed_libraries':116,'elapsed_seconds':time.perf_counter()-start})

if __name__=='__main__':main()

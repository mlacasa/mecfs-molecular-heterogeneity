"""D068: bounded, verified staging of published pseudobulks; no raw cell reads."""
import json, shutil, sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import psutil
from gse214283_h3_pseudobulk import sha, write, SLUGS

PARENT='20261114T080952799533Z_GSE214283_pseudobulk_qc_v001'
CLINICAL='20261112T182307093972Z_GSE214283_source_resolution_v001'
ENTRY='20261112T172054986707Z_GSE214283_candidate_entry_v002'

def fixture(path):
    with h5py.File(path,'x') as h:
        h['counts']=np.array([[1,2,3],[4,5,6]],dtype=np.int64)
        h['library']=np.array(['A','B'],dtype='S')
        h['gene']=np.array(['g1','g2','g3'],dtype='S')
        h['valid_masks']=np.array([[True,False],[True,True]],dtype=bool)

def main(w,root):
    run=json.loads((w/'run.json').read_text());assert run['scientific_gate']['gate']=='H4'
    assert shutil.disk_usage(w).free>40*1024**3 and psutil.virtual_memory().available>8*1024**3
    assert not (w/'results/DEPENDENCIES.json').exists()
    deps=[];manifests={}
    def verified(rid,name,copy=True):
        prior=root/'06_results/runs'/rid;mf=prior/'publication_manifest.json'
        entries=json.loads(mf.read_text(encoding='utf8'))['files']
        expected={x['path']:x['sha256'] for x in entries}['results/'+name]
        source=w.parent/rid/'results'/name
        if not source.exists():source=prior/'results'/name
        assert sha(source)==expected,name
        target=w/'inputs'/name if copy else source
        if copy:
            assert not target.exists();shutil.copyfile(source,target);assert sha(target)==expected
        deps.append({'canonical':(prior/'results'/name).relative_to(root).as_posix(),'local':str(target),'sha256':expected,'reused_without_copy':not copy})
        manifests[rid]=sha(mf)
        return target
    for name in ['libraries.csv','genes.csv','pseudobulk_QC.csv']:verified(PARENT,name)
    paths={s:str(verified(PARENT,'pseudobulk_'+s+'.h5',False)) for s in SLUGS}
    cross=pd.read_csv(verified(CLINICAL,'verified_donor_visit_clinical_crosswalk.csv'))
    verified(ENTRY,'clinical_bin_dictionary_xlsx.csv')
    meta=pd.read_csv(w/'inputs/libraries.csv');assert cross.accession.is_unique
    c=cross.set_index('accession').loc[meta.accession].reset_index()
    for a,b in [('donor','donor'),('visit','visit'),('sex','sex'),('group','disease state'),('batch','chromium batch')]:
        assert np.array_equal(meta[a],c[b]),(a,b)
    assert c.age_binned.notna().all() and np.array_equal(c.age_binned,c['age bin'])
    meta['age_bin']=c.age_binned.astype(int);assert set(meta.age_bin)=={1,2,3,4}
    assert (meta.groupby('donor')[['group','sex','batch','age_bin']].nunique()==1).all().all()
    assert meta.groupby('donor').visit.apply(lambda z:set(z)=={'D1','D2'}).all()
    meta.to_csv(w/'inputs/analysis_metadata.csv',index=False)
    deps.append({'canonical':None,'local':str(w/'inputs/analysis_metadata.csv'),'sha256':sha(w/'inputs/analysis_metadata.csv'),'derived_from_verified_crosswalk':True})
    write(w/'results/DEPENDENCIES.json',{'parent_manifest_sha256':manifests,'inputs':deps})
    write(w/'inputs/hdf5_paths.json',paths)
    fixture(w/'inputs/orientation_fixture.h5')
    sys.path.insert(0,str(root/'04_scripts/00_setup'))
    from provenance import environment_evidence
    ev=environment_evidence(root,'scrna_pilot_python')
    write(w/'results/staging_environment_evidence.json',ev)
    shutil.copyfile(root/ev['validation_file'],w/'results/staging_environment_validation.json')
    write(w/'results/RESOURCE_BUDGET.json',{'incremental_budget_GiB':40,'free_bytes':shutil.disk_usage(w).free,'available_RAM_bytes':psutil.virtual_memory().available,'original_matrices_read':False,'inputs_reused_H3':True,'cache_results_temp_environment_margin':'<0.5 GiB reused inputs, <=5 results, <=5 temp, <=10 publication/cache, remainder margin; environment unchanged'})
    params=json.loads((w/'parameters.yaml').read_text());params['H4']={'protocol':'05_analysis/scrna/GSE214283_H4_NORMALIZATION_V1.md','parent':PARENT,'gene_filter':'raw CPM>=1 in >=12 distinct donors, either visit; main mask; flags6/29','normalization':'TMM per population/mask; all116 libraries jointly; logCPM prior2','reference':'main library closest median log size, fixed across masks','sensitivity':'main ratio prior2 and TMM prior0.5; six masks','no_inference':True}
    write(w/'parameters.yaml',params)
    print('Verified H3 inputs and clinical age; fixture and resource budget ready')

if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))

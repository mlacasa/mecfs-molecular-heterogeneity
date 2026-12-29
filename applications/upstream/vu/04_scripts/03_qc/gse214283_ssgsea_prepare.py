"""D070 verify and reuse only normalized and mapping artifacts, never raw cells."""
import sys,json,shutil
from pathlib import Path
import psutil
from gse214283_h3_pseudobulk import sha,write,SLUGS,MASKS
H4='20261114T112440844649Z_GSE214283_normalization_v002'
MAP='20261114T120935945444Z_GSE214283_hallmark_preflight_v001'
H3='20261114T080952799533Z_GSE214283_pseudobulk_qc_v001'
def main(w,root):
    run=json.loads((w/'run.json').read_text());assert run['scientific_gate']['gate']=='H8'
    assert shutil.disk_usage(w).free>15*1024**3 and psutil.virtual_memory().available>8*1024**3
    deps=[];paths={};hashes={}
    def verify(rid,name,copy=True):
        base=root/'06_results/runs'/rid;mf=base/'publication_manifest.json'
        expected={x['path']:x['sha256'] for x in json.loads(mf.read_text(encoding='utf8'))['files']}
        source=w.parent/rid/'results'/name
        if not source.exists():source=base/'results'/name
        assert sha(source)==expected['results/'+name]
        target=w/'inputs'/name if copy else source
        if copy:
            assert not target.exists();shutil.copyfile(source,target);assert sha(target)==expected['results/'+name]
        deps.append({'source':(base/'results'/name).relative_to(root).as_posix(),'local':str(target),'sha256':expected['results/'+name],'reused_without_copy':not copy});hashes[rid]=sha(mf)
        paths[name]=str(target)
    for s in SLUGS:
        for m in MASKS:verify(H4,f'{s}_{m}_normalized.rds',False)
        verify(H4,s+'_method_sensitivities.rds',False)
        verify(H4,s+'_gene_flags.csv')
    verify(H4,'analysis_metadata.csv');verify(H3,'pseudobulk_QC.csv')
    for n in ['gene_mapping_audit.csv','hallmark_member_audit.csv','hallmark_coverage.csv','fixed_background_ensembl.json','fixed_Hallmark_members_ensembl.json','original_symbol_members_sensitivity.json','MT_symbol_ids_by_population.json']:verify(MAP,n)
    write(w/'inputs/paths.json',paths);write(w/'results/DEPENDENCIES.json',{'inputs':deps,'parent_publication_sha256':hashes})
    sys.path.insert(0,str(root/'04_scripts/00_setup'));from provenance import environment_evidence
    ev=environment_evidence(root,'scrna_pilot_python');write(w/'results/staging_environment_evidence.json',ev)
    shutil.copyfile(root/ev['validation_file'],w/'results/staging_environment_validation.json')
    write(w/'results/RESOURCE_BUDGET.json',{'incremental_GiB':15,'free_bytes':shutil.disk_usage(w).free,'available_RAM_bytes':psutil.virtual_memory().available,'breakdown':'reused inputs<0.5; results<=2; temp<=2; publication/cache<=4; remainder margin; environments unchanged'})
    p=json.loads((w/'parameters.yaml').read_text());p['scoring']={'protocol':'05_analysis/scrna/GSE214283_SSGSEA_DESCRIPTIVE_V1.md','method':'GSVA2.4.9 ssGSEA','alpha':.25,'normalize':False,'min_genes':10,'min_fraction':.5,'order':'radix Ensembl','mappings':['CHIP','original_symbol'],'masks':MASKS,'scope':'scores and technical descriptions only; no disease tests','rRNA_branch':'NOT_EVALUATED'}
    if run['stage']=='ssgsea_tie_average':
        p['scoring'].update(protocol='05_analysis/scrna/GSE214283_SSGSEA_TIE_AVERAGE_V1.md',method='Tie-position expectation of GSVA2.4.9 walk; explicit custom variant',random_order_seed_base=2026111471)
    write(w/'parameters.yaml',p)
    print('Validated H4 normalized matrices and D069 mapping; no normalization rerun')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))

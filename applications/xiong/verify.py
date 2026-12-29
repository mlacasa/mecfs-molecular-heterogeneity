"""Independent algebraic and denominator checks on every archived primary baseline vector."""
from pathlib import Path
import sys,json,shutil,hashlib
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist,squareform
from data_d137 import sha

def main(work):
    out=work/'results';job=json.loads((work/'run.json').read_text());ds=job['dataset']
    geo=pd.read_csv(out/'geometry.csv.gz');prof=pd.read_csv(out/'profiles.csv.gz')
    hn=pd.read_csv(out/'angular_distribution.csv.gz').groupby(['context','system','origin','pair'])
    assert hn['count'].sum().equals(hn.valid_pairs.first())
    primary={};nblocks=0
    for p in out.glob('*/block80_scores.npz'):
        z=np.load(p);keys=json.loads(p.with_name('axes_eigenvalues.json').read_text());nblocks+=len(keys)
        x=np.column_stack([z[k] for k,*_ in keys]);name=p.parent.name;g=prof[(prof.context==name)&(prof.representation=='block80')].set_index('donor').loc[z['ids']].group.eq('P').values
        v=np.sqrt(x[g].var(0,ddof=1).sum()/x[~g].var(0,ddof=1).sum())
        row=geo[(geo.context==name)&(geo.representation=='block80')].iloc[0]
        assert np.isclose(v,row.ratio) and row.patients==g.sum() and row.controls==(~g).sum()
        if p.with_name('block80_followup.npz').exists():
            y=np.load(p.with_name('block80_followup.npz'));assert set(z.files)==set(y.files)
        primary[name]=v
    prev=next(work.parent.glob('*_'+ds+'_geometric_pilot_v001'))
    targets={'GSE293840':{'plasma':'plasma_primary_TMM'},'GSE214283':{n:n+'_tie' for n in primary},'BioMapAI':{n:n for n in ['QC957','QC730','ZIP730']}}[ds]
    for k,v in targets.items():
        tab=pd.read_csv(prev/'results'/v/'distance_summary.csv').query("metric=='euclid_sd'").set_index('pair')
        anchor=tab.loc['PP','rms']/tab.loc['CC','rms']
        assert np.isclose(anchor,geo.query("context==@k and representation=='original'").ratio.item())
    if ds=='BioMapAI':
        u=pd.read_csv(out/'heldout_losses.csv.gz')
        assert not u.duplicated(['context','system','donor','visit']).any()
        assert u.groupby(['context','donor']).fold.nunique().max()==1
    sources=json.loads((out/'input_hashes.json').read_text())
    for p,h in sources.items():assert sha(Path(p))==h
    (out/'final_verification.json').write_text(json.dumps({'historical_anchors_checked':targets,'recomputed_primary_contexts':len(primary),'blocks':nblocks,'checked_all_angular_histograms':True,'source_files_rehashed':len(sources),'status':'verified numerical invariants, not independent scientific replication'},indent=2))
    pars=json.loads((work/'parameters.yaml').read_text());pars['analysis_parameters']={'protocol':'code_snapshot/PROTOCOLO.md','seed':291126,'primary':0.8,'resampling_draws':300,'sensitivity':[0.7,0.9,1,2],'data_sources':'results/input_hashes.json'}
    (work/'parameters.yaml').write_text(json.dumps(pars,indent=2))
    shutil.copyfile(work/'D137_execution.log',work/'logs'/'analysis.log')
    deps=json.loads((out/'checks.json').read_text())['environment']
    with (work/'session_info.txt').open('a') as f:f.write('\nD137 '+json.dumps(deps)+'\n')
    (out/'analysis_source_hashes.json').write_text(json.dumps({p.name:sha(p) for p in (work/'code_snapshot').iterdir() if p.is_file() and p.suffix in ['.py','.md','.csv']},indent=2))
if __name__=='__main__':main(Path(sys.argv[1]))

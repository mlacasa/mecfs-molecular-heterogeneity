"""Verify provenance and numerical identities, write supplementary reading table."""
from pathlib import Path
import argparse,json
import pandas as pd
import numpy as np
from scipy.stats import rankdata
from gardella_common import sha,load_data,model_inputs,resid
from gardella_permutation import permutations

p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('source_map',type=Path)
args=p.parse_args();inp=args.work/'inputs';out=args.work/'output'
sources=json.loads(args.source_map.read_text(encoding='utf-8-sig'))
assert all(sha(inp/s['file'])==s['sha256'] for s in sources)
def table(n):return pd.read_csv(out/(n+'.csv'))
hist,pub,inputs,feat,checks=load_data(inp)
screen=table('A4_screen'); assert len(screen)==212
maxs=table('A4_max_quantiles'); null=pd.read_csv(out/'A4_null_draws.csv.gz')
assert len(null)==2*2*(10000+200)
max_diff=0
for release in ['continuous','ordinal']:
    m=hist if release=='continuous' else pub
    for g,bit in [('P',0),('C',1)]:
        d=m.dropna().query('group==@g')
        y,base,mol=model_inputs(d,feat,'rank'); design=np.column_stack(list(base.values()))
        v=rankdata(np.column_stack(list(feat.values()))[d.index],axis=0)
        rx=resid(v,design); ry=resid(y,design)
        seed=1384502+100*(release=='ordinal')+10*bit
        # The generator fills each block for all 10,000 draws before the next block.
        ix,blocks=permutations(d,10000,np.random.default_rng(seed))
        nn=null.query('release==@release and phase=="main" and group==@g').sort_values('draw')
        for j in (0,123,9999):
            nr=resid(y-ry+ry[ix[j]],design)
            rho=(nr@rx)/(np.linalg.norm(nr)*np.linalg.norm(rx,axis=0))
            max_diff=max(max_diff,abs(max(abs(rho))-nn.iloc[j].max_abs_r))
        for ix0 in blocks.values():
            assert np.isin(ix[:,ix0],ix0).all()
    a=screen.query('release==@release'); assert (a.p_max_group+1e-10>=a.p_individual).all()
    assert (a.p_max_joint+1e-10>=a.p_max_group).all()
assert max_diff<1e-10
models=table('A5_models');coef=table('A5_coefficients');cmp=table('A5_nested_comparisons')
gain=table('A5_gain_calibration'); cv=table('A5_cv_summary')
rows=[]; max_model_error=0
desc={'M0':'Age, BMI, sex, site','M1':'+ global radius','M2':'+ metabolic radius','M3':'+ both radii',
      'M4':'+ both radii and unit metabolic PC1','M5':'+ both radii and signed metabolic PC1',
      'D':'+ unit metabolic PC1','M1U':'+ global radius and unit metabolic PC1'}
for r in models.itertuples(index=False):
    rb=cmp.query('group==@r.group and branch==@r.branch and full==@r.model and reduced=="M3"')
    cvhit=cv.query('scheme=="5fold" and model==@r.model and group==@r.group')
    z=dict(group=r.group,branch=r.branch,model=r.model,n=r.n,predictors=desc[r.model],
           fitted_R2=r.R2,adjusted_R2=r.adj_R2,residual_SE_rank=r.residual_SE)
    if len(rb):
        term='unit' if r.model=='M4' else 'signed'
        c=coef.query('group==@r.group and branch==@r.branch and model==@r.model and term==@term').iloc[0]
        max_model_error=max(max_model_error,abs(c.partial_r**2-rb.iloc[0].partial_R2))
        z.update(delta_R2_vs_both_radii=rb.iloc[0].delta_R2,partial_R2_vs_both_radii=rb.iloc[0].partial_R2,
                 partial_r_beyond_both_radii=c.partial_r)
        if r.branch=='rank':
            k=('unit direction' if term=='unit' else 'coordinate')+'|metabolic PC1'
            h=gain.query('group==@r.group and release=="continuous" and feature==@k').iloc[0]
            max_model_error=max(max_model_error,abs(h.delta_R2-rb.iloc[0].delta_R2))
            z.update(p_conditional=h.p_conditional,p_max44=h.p_max_44)
    if r.branch=='rank' and len(cvhit):
        h=cvhit.iloc[0];z.update(heldout_RMSE_raw_endpoint=h.RMSE,heldout_delta_RMSE_vs_M3=h.delta_RMSE_vs_M3,
                  heldout_R2=h.R2_out,heldout_calibration_slope=h.calibration_slope)
    rows.append(z)
assert max_model_error<2e-11
pd.DataFrame(rows).to_csv(out/'A5_reading_table.csv',index=False,float_format='%.10g')
cvlog=table('A5_fold_QA')
assert len(cvlog)==103 and (cvlog.overlap==0).all() and (cvlog.outer_train+cvlog.outer_test==168).all()
assert cvlog.query('scheme=="LOSO"').heldout_site_excluded_from_PCA.all()
chosen=table('A5_inner_selection')
assert len(chosen)==206 and (chosen.common_candidates>0).all()
boot=pd.read_csv(out/'A5_model_boot.csv.gz')
assert len(boot)==2000*2*2*8 and len(table('A5_invalid_boot'))==0
website=pd.read_csv(inp/'peak_distances.csv')
assert len(website)==288 and (website.pairs==(website.n*(website.n-1)//2)).all()
audit=dict(**checks,input_hashes_matched=len(sources),screen_cells=len(screen),maximum_null_reproduction_error=max_diff,
          max_incremental_identity_error=max_model_error,permutation_checks='3 main indices x 2 releases x 2 groups plus all exchange blocks',
          outer_splits_without_overlap=len(cvlog),nested_heldout_selection_checks=len(chosen),
          cv_max_retained=int(chosen.retained_axes.max()),cv_min_retained=int(chosen.retained_axes.min()),
          fit_boot_draws_complete=int(boot.draw.nunique()),non_evaluable_boots=0,
          distinct_pair_summary_cells=len(website))
(out/'independent_checks.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
print(json.dumps(audit))

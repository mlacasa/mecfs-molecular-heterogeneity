"""Nested complete-case diagnostic and weighted distinct-pair verification. No follow-up records."""
import argparse
import json
from pathlib import Path
from analysis import *
from scipy.spatial.distance import squareform,pdist

def main(scratch):
    meta,z,blocks=inputs(scratch)
    extended=meta[['age','female','bmi','creatinine','crp']].notna().all(axis=1).to_numpy()
    for analyte in ('creatinine','crp'):
        assert np.array_equal(extended,meta[['age','female','bmi',analyte]].notna().all(axis=1))
    g=meta.P.to_numpy()[extended];rows=[];attr=[];qc=[]
    cols=['age','female','bmi'];x=meta.loc[extended,cols].to_numpy()
    w,_,_,passed=diagnostics('C2_same_176',x,g,cols);assert passed
    for k,(names,z,V) in blocks.items():
        a=z[extended]
        res=fit_residual(a,g,x)
        evaluate(rows,attr,'C2_same_176','residual_fixed',k,names,res,V,g)
        evaluate(rows,attr,'C2_same_176','overlap_fixed',k,names,a,V,g,w)
        res0,v0=newbasis(res)
        evaluate(rows,attr,'C2_same_176','residual_refit',k,names,res0,v0,g)
    write_csv(rows,'A3_C2_same_176')
    write_csv(attr,'A3_C2_same_176_analytes')
    result=pd.read_csv(TABLE/'A3_dispersion.csv')
    for tag,cols in CFG['models'].items():
        keep=meta[cols].notna().all(axis=1).to_numpy()
        g=meta.P.to_numpy()[keep];x=meta.loc[keep,cols].to_numpy(float)
        w,_,_,passed=diagnostics(tag,x,g,cols);assert passed
        for k in CFG['primary']:
            names,a,V=blocks[k];s=(a@V)[keep]
            archived=result[(result.model==tag)&(result.branch=='overlap_fixed')&(result.system==k)].iloc[0]
            for lab,group in [('P',g),('C',~g)]:
                norm=w[group]/w[group].sum()
                pair=np.outer(norm,norm);tri=np.triu_indices(len(norm),1)
                explicit=np.average(squareform(pdist(s[group],'sqeuclidean'))[tri],weights=pair[tri])
                ratio_identity=float(explicit-archived['rms_'+lab]**2)
                checkclose(explicit,archived['rms_'+lab]**2)
                qc.append(dict(model=tag,system=k,group=lab,discrepancy=ratio_identity))
    write_csv(qc,'A3_weighted_identity')
    edges=[]
    for v in ('creatinine','crp'):
        d=meta.loc[extended,['P',v]].copy()
        for lab,gp in [('P',True),('C',False)]:
            vals=d.loc[d.P.eq(gp),v].to_numpy();other=d.loc[~d.P.eq(gp),v].to_numpy()
            edges.append(dict(marker=v,group=lab,n=len(vals),min=vals.min(),q25=np.quantile(vals,.25),median=np.median(vals),q75=np.quantile(vals,.75),q95=np.quantile(vals,.95),q99=np.quantile(vals,.99),max=vals.max(),n_floor_zero=(vals==0).sum(),distinct=len(np.unique(vals)),below_other_min=(vals<other.min()).sum(),above_other_max=(vals>other.max()).sum()))
    write_csv(edges,'A3_marker_support')
    (QA/'weighted_checks.json').write_text(json.dumps(dict(max_pair_trace_error=max(abs(a['discrepancy']) for a in qc),
                 n_pair_checks=len(qc),shared_C4_complete_P=int(meta.loc[extended,'P'].sum()),shared_C4_complete_C=int((~meta.loc[extended,'P']).sum())),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--scratch',type=Path,required=True);main(p.parse_args().scratch)

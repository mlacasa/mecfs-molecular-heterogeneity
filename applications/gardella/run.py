"""Run in a new run_workspace scratch directory. See README for raw and derived input conventions."""
from pathlib import Path
import sys,json,platform,time,warnings
import numpy as np,pandas as pd,scipy,sklearn
from threadpoolctl import threadpool_limits
from data_d137 import data,sha
from geometry import analyze,Results
from comparisons import reproduction,clinical_analysis,crossmodal

def main(work):
    run=json.loads((work/'run.json').read_text());ds=run['dataset'];scratch=work.parent.parent;out=work/'results'
    with threadpool_limits(limits=1):
        ctx,g,cs,b=data(ds,scratch,out);res=Results()
        if ds=='BioMapAI':reproduction(scratch,res,out)
        for name,(x,y,labs) in ctx.items():
            print(name,x.shape,flush=True);analyze(res,name,x,y,labs,g,out,ds!='BioMapAI')
        if cs:
            crossmodal(res,g);clinical_analysis(res,ctx,g,cs,b)
        for k,rows in res.tables.items():
            tab=pd.DataFrame(rows);tab.to_csv(out/(k+'.csv.gz'),index=False)
        if cs:
            h=pd.DataFrame(res.tables['heldout_losses'])
            v=h.groupby(['context','system','visit']).agg(n=('donor','nunique'),rows=('donor','size'),base=('base','mean'),with_pf=('with_pf','mean'))
            assert (v.n==v.rows).all()
            v['gain_pct']=100*(1-v.with_pf/v.base);v.to_csv(out/'heldout_summary.csv')
        geo=pd.DataFrame(res.tables['geometry'])
        assert geo.top5.between(0,1+1e-12).all()
        assert not geo.duplicated(['context','representation']).any()
        (out/'checks.json').write_text(json.dumps({'contexts':list(ctx),'row_counts':{k:len(v) for k,v in res.tables.items()},'checks':'finite inputs, shared basis, complete training Gram rotation for all eligible blocks, memberships and donor design','environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__}},indent=2))
if __name__=='__main__':main(Path(sys.argv[1]))

"""Run each checkpoint after copying the frozen, hash-verified inputs into scratch."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import argparse
from datetime import datetime,timezone
from pathlib import Path
import platform,time,json
import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits,threadpool_info
from gardella_common import load_data,sha

p=argparse.ArgumentParser()
p.add_argument('work',type=Path)
p.add_argument('phase',choices=['perm','models','cv','figures'])
args=p.parse_args()
inp=args.work/'inputs'; out=args.work/'output'; out.mkdir(exist_ok=True)
t=time.monotonic();start=datetime.now(timezone.utc).isoformat()
if __name__=='__main__':
    with threadpool_limits(limits=1):
        hist,pub,inputs,features,checks=load_data(inp)
        arch=pd.read_csv(inp/'peak_axes.csv')
        if args.phase=='perm':
            import gardella_permutation as mod
            mod.run(out,hist,pub,features,arch)
        elif args.phase=='models':
            import gardella_models as mod
            mod.run(out,hist,features)
        elif args.phase=='cv':
            import gardella_cv as mod
            mod.run(out,hist,inputs)
        else:
            import gardella_figures as mod
            mod.run(out)
        timing=dict(start_utc=start,completed_utc=datetime.now(timezone.utc).isoformat(),seconds=time.monotonic()-t,
                    phase=args.phase,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
                    system=platform.node(),threadpools=threadpool_info(),checks=checks,
                    source_sha256={s.name:sha(s) for s in [Path(__file__),Path(mod.__file__),Path(__file__).with_name('gardella_common.py')]},
                    input_sha256={s.name:sha(s) for s in sorted(inp.iterdir()) if s.is_file()})
        (out/(args.phase+'_verification.json')).write_text(json.dumps(timing,indent=2),encoding='utf8')
        print(args.phase,checks,'seconds',timing['seconds'],flush=True)

"""Descriptive association between day-one peak oxygen uptake and fixed D137 baseline radii."""
from pathlib import Path
import sys,json,hashlib
import pandas as pd,numpy as np
parent,work=map(Path,sys.argv[1:]);R=work/'results'
src=parent/'results/profiles.csv.gz'
h=hashlib.sha256(src.read_bytes()).hexdigest()
manifest=json.loads((parent/'publication_manifest.json').read_text(encoding='utf8'))
assert next(x['sha256'] for x in manifest['files'] if x['path']=='results/profiles.csv.gz')==h
local=work/'inputs/profiles.csv.gz';local.write_bytes(src.read_bytes())
meta=pd.read_csv(next((work/'inputs').rglob('sample_metadata.tsv')),sep='\t')
assert meta.sample_id_0.is_unique and meta.tube_id.is_unique and meta.passQC.all()
p=pd.read_csv(local)
primary=p[p.representation=='block80']
m=primary.merge(meta,left_on='donor',right_on='sample_id_0',validate='one_to_one')
assert len(m)==len(meta)==len(primary)==168 and ((m.group=='P')==(m.phenotype=='MECFS')).all()
assert m.pre_post_cpet.str.startswith('D1-PRE').all()
cols=['group','test_site','sex']
m.groupby(cols).vo2peak1.agg(['count','size']).reset_index().to_csv(R/'coverage.csv',index=False)
rows=[]
for rep,frame in p.groupby('representation'):
    d=frame.merge(meta,left_on='donor',right_on='sample_id_0',validate='one_to_one')
    for group,sg in d.groupby('group'):
        for site in ['all','omit_ITH','omit_LA','omit_NYC']:
            if site!='all' and rep!='block80':continue
            q=sg if site=='all' else sg[sg.test_site!=site[5:]]
            q=q.dropna(subset=['vo2peak1','control_radius','age','bmi','sex','test_site'])
            y=q[['vo2peak1','control_radius']].rank().to_numpy()
            x=pd.concat([q[['age','bmi']].rank(),pd.get_dummies(q[['sex','test_site']],drop_first=True,dtype=float)],axis=1).to_numpy(dtype=float)
            x=np.column_stack([np.ones(len(q)),x])
            res=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
            rows.append(dict(representation=rep,group=group,sites=site,n=len(q),rho=np.corrcoef(y.T)[0,1],partial=np.corrcoef(res.T)[0,1],adjustment_rank=np.linalg.matrix_rank(x)))
pd.DataFrame(rows).to_csv(R/'oxygen_by_radius.csv',index=False)
(R/'checks.json').write_text(json.dumps(dict(parent=parent.name,profiles_sha256=h,keys=168,available=int(m.vo2peak1.notna().sum()),match='exact sample_id_0 to frozen donor, one-to-one, phenotype confirmed',scope='descriptive within group; ranks residualized for age BMI sex and site; no imputation'),indent=2))

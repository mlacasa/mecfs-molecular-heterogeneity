"""Run inside the D138 scratch workspace on staged, versioned inputs."""
from pathlib import Path
import hashlib,json,sys,zipfile,re
import xml.etree.ElementTree as ET
import pandas as pd,numpy as np
work=Path(sys.argv[1]);src=work/'inputs'
hist=pd.read_csv(next(src.rglob('sample_metadata.tsv')),sep='\t').set_index('sample_id_0')
p=src/'current.tsv'
assert hashlib.sha1(b'blob '+str(p.stat().st_size).encode()+b'\0'+p.read_bytes()).hexdigest()=='8c2af9d83d983f4497de041474457abaaa623418'
new=pd.read_csv(p,sep='\t');assert new.sample_id_0.is_unique and new.patient.is_unique
with zipfile.ZipFile(src/'S1.xlsx') as z:
 ns=dict(m='http://schemas.openxmlformats.org/spreadsheetml/2006/main')
 strings=[''.join(si.itertext()) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
 rows=[]
 for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//m:row',ns):
  vals={}
  for c in row:
   col=re.sub(r'\d','',c.get('r'));v=c.findtext('m:v','',ns);vals[col]=strings[int(v)] if c.get('t')=='s' else v
  if str(vals.get('A','')).isdigit():rows.append((int(vals['A']),pd.to_numeric(vals.get('F'),errors='coerce')))
 supp=pd.Series(dict(rows)).reindex(new.patient)
 assert len(rows)==len(set(i for i,_ in rows))==168 and np.allclose(supp,new.vo2_peak_binned,equal_nan=True)
cur=new.set_index('sample_id_0').loc[hist.index];encoded=pd.cut(hist.vo2peak1,[0,15,20,25,30,50],labels=False)+1
assert np.allclose(encoded,cur.vo2_peak_binned,equal_nan=True) and (cur.phenotype==hist.phenotype).all()
prof=pd.read_csv(src/'profiles.csv.gz').query("representation=='block80'").set_index('donor');assert set(prof.index)==set(cur.index) and prof.index.is_unique
dat=cur.join(prof[['control_radius','group']],validate='one_to_one')
out=[]
for g,rows in dat.groupby('group'):
 q=rows.dropna(subset=['control_radius','vo2_peak_binned','age_binned','bmi_binned','sex','test_site'])
 y=q[['vo2_peak_binned','control_radius']].rank().to_numpy()
 x=pd.concat([q[['age_binned','bmi_binned']].rank(),pd.get_dummies(q[['sex','test_site']],drop_first=True,dtype=float)],axis=1)
 design=np.column_stack([np.ones(len(q)),x]);res=y-design@np.linalg.lstsq(design,y,rcond=None)[0]
 out.append(dict(group=g,n=len(y),rho_bins=np.corrcoef(y.T)[0,1],partial_bins=np.corrcoef(res.T)[0,1]))
pd.DataFrame(out).to_csv(work/'results/oxygen_current_bins.csv',index=False)
(work/'results/version_audit.json').write_text(json.dumps(dict(aggregate_only=True,head='31796312ca6fcd7422c8c4894346d3caa741c2fb',historical_value_current_bin_agreement=119,missing_matched=49,author_numbered_S1_rows=168,sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src.rglob('*') if p.is_file()}),indent=2))

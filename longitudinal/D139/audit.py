from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,sys,zipfile,os
from scipy import stats
from scipy.spatial.distance import pdist,cdist
root=Path.cwd()
out=root/'results'
base=root.parents[1]
w=base/'D139'
a=base/'runs/20261129T153625178842Z_BioMapAI_systems_geometry_v001/results'
raw=base/'biomap_geometry_phase1_20261128'
chem=next(raw.glob('QC-norm Data Common wImp*.csv'))
clin=base/'runs/20261128T160258022577Z_BioMapAI_geometric_source_audit_v001/results/clinical_individual_all_sources.csv.gz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(f,o):f.write_text(json.dumps(o,indent=2,ensure_ascii=False,default=str),encoding='utf8')
def save(n,x):pd.DataFrame(x).to_csv(out/(n+'.csv'),index=False)
def record(paths):
 paths=list(paths)
 dump(out/'input_hashes.json',{p.relative_to(base).as_posix():sha(p) for p in paths})
 dump(root/'input_manifest.json',[dict(path=p.relative_to(base).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in paths])
 param=json.loads((root/'parameters.yaml').read_text())
 param.update(seed=1392026,protocol_sha=sha(root/'code_snapshot/05_analysis/D139/PROTOCOL.md'),script_sha=sha(Path(__file__)))
 dump(root/'parameters.yaml',param)
rng=np.random.default_rng(1392026)
times=['D1-PRE','D1-POST','D2-PRE','D2-POST']
families=['Energy','Cofactors and Vitamins']
tri=['succinate','fumarate','malate']
import xml.etree.ElementTree as ET,re
src=w/'Germain.xlsx'
assert sha(src)=='359319c4219e445a0e60870d6d232d7862d676e63927a6fbec161f2717c4ecf3'
assert sha(chem)=='3dfec370f89732019ee797c5a7e53afbe99731efb68af728cd9283d1eafe5e55'
record([src,chem])
z=zipfile.ZipFile(src)
strings=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
def read(n):
 arr=np.full((1164,420),None,object)
 for ev,row in ET.iterparse(z.open(f'xl/worksheets/sheet{n}.xml')):
  if not row.tag.endswith('}row'):continue
  i=int(row.get('r'))-1
  for c in row:
   v=c.find('{*}v')
   if v is None or v.text is None:continue
   j=0
   for ch in re.match('[A-Z]+',c.get('r'))[0]:j=j*26+ord(ch)-64
   arr[i,j-1]=strings[int(v.text)] if c.get('t')=='s' else float(v.text)
  row.clear()
 return arr
x,y=read(2),read(3)
assert np.array_equal(x[:7,16:],y[:7,16:]) and np.array_equal(x[8:,1:3],y[8:,1:3])
m=pd.DataFrame(x[:7,16:].T,columns=['id','g','t','sex','age','bmi','bell'])
assert not m.duplicated(['id','t']).any() and m.groupby('id')[['sex','g','age','bmi','bell']].nunique().max().max()==1
print(m.isna().sum(),m.groupby(['g','t']).size(),m.groupby('g').bell.nunique())
print(m.groupby(['id','g']).size().groupby(level=1).value_counts())
assert m.id.nunique()==105 and m.g.isin(['CFS','Control']).all()
m.to_csv(w/'meta.csv',index=False)
feat=pd.DataFrame(x[8:,:15],columns=x[7,:15])
assert feat.BIOCHEMICAL.is_unique
B=pd.read_csv(chem).set_index('CHEMICAL_NAME')
def token(n):return re.sub(r' \(vitamin b5\)$','',n.lower())
rows=[]
for i,row in feat.iterrows():
 f=row['SUPER PATHWAY']
 if f not in families:continue
 n=row.BIOCHEMICAL
 matches=[j for j in B.index if token(j)==token(n) and B.at[j,'SUPER_PATHWAY']==f]
 assert len(matches)<=1
 r=dict(family=f,index=i,Germain=n,Bio=matches[0] if matches else '',missing=int(pd.isna(x[i+8,16:]).sum()),zeros=int((y[i+8,16:]==0).sum()))
 for key in ['CAS','HMDB','KEGG','PUBCHEM','COMP_ID']:
  r['G_'+key]=row[key.replace("_"," ")]
  if matches:r['B_'+key]=B.at[matches[0],key]
 rows.append(r)
f=pd.DataFrame(rows)
assert f[f.Bio!=''].Bio.is_unique
save('chem_map',f);f.to_csv(w/'map.csv',index=False)
print(f.groupby('family').agg({'missing':'sum','zeros':'sum','Germain':'size'}))
print(f.groupby('family').apply(lambda r:(r.Bio!='').sum()))
print(f.loc[(f.Bio!='')&(f.G_COMP_ID!=f.B_COMP_ID),['Germain','Bio','G_COMP_ID','B_COMP_ID','G_HMDB','B_HMDB']])
for mat in (x,y):
 v=mat[8:,16:]
 sel=np.where(v=='x')[0]
 print('x entries',len(sel),feat.iloc[np.unique(sel)].BIOCHEMICAL.to_list()[:10])
 v[v=='x']=None
X=x[8:,16:].astype(float).T;Y=y[8:,16:].astype(float).T
ix=f['index'].to_numpy()
print('finite/min/nan/zero orig',np.isfinite(Y[:,ix]).all(),np.nanmin(Y[:,ix]),np.isnan(X[:,ix]).sum(),np.nansum(X[:,ix]==0))
np.savez(w/'int.npz',X=X[:,ix],Y=Y[:,ix])
save('visits',m.groupby(['g','t','sex']).size().rename('n').reset_index())
dump(out/'qc.json',dict(ids=m.id.nunique(),counts={str(k):int(v) for k,v in m.groupby(['g','t']).size().items()},source_features=len(feat),selected=len(f),missing_metadata=m.isna().sum().to_dict(),duplicated_person_time=int(m.duplicated(['id','t']).sum()),bell_distinct=m.groupby('g').bell.nunique().to_dict(),finite_imputed=bool(np.isfinite(Y[:,ix]).all()),minimum=float(np.nanmin(Y[:,ix])),missing_raw=int(np.isnan(X[:,ix]).sum())))


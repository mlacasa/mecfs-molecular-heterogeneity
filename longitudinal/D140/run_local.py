from pathlib import Path
import json,sys,hashlib,subprocess,os,shutil
here=Path(__file__).resolve().parent
def read(n):return json.loads((here/n).read_text(encoding="utf-8-sig"))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for k,x in read('runs.json').items():
    assert digest(here/(k+'.py'))==x['script'] and digest(here/'PROTOCOL.md')==x['protocol']
if len(sys.argv)==1:
    print('Stage scripts verified. To run on supplied inputs: python run_local.py WORKSPACE')
    sys.exit(0)
base=Path(sys.argv[1]).resolve()
for name,sha in read('inputs.json').items():
    p=base/name
    if not p.is_file() or digest(p)!=sha:raise SystemExit('Missing or changed input: '+name)
for f in (here/'reference').rglob('*'):
    if not f.is_file():continue
    dest=base/f.relative_to(here/'reference')
    if dest.exists():
        if digest(dest)!=digest(f):raise SystemExit('Existing reference differs: '+str(dest))
    else:
        dest.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(f,dest)
for name in ('ger','bio'):
    dest=base/'output_D140'/name
    dest.mkdir(parents=True,exist_ok=False)
    (dest/'results').mkdir()
    (dest/'parameters.yaml').write_text('{}')
    pr=dest/'code_snapshot/05_analysis/D140/PROTOCOL.md'
    pr.parent.mkdir(parents=True)
    pr.write_bytes((here/'PROTOCOL.md').read_bytes())
    subprocess.run([sys.executable,'-B',str(here/(name+'.py'))],cwd=dest,check=True,
        env={**os.environ,'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    for f in (dest/'results').glob('*.csv'):
        ref=here/'aggregates'/(name+'_'+f.name)
        print(name,f.name,'byte match' if digest(ref)==digest(f) else 'inspect precision or line endings')

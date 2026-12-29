from pathlib import Path
import hashlib,sys,subprocess,json,os
here=Path(__file__).resolve().parent
def read(n):return json.loads((here/n).read_text(encoding="utf-8-sig"))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for k,x in read('runs.json').items():
    assert digest(here/(k+'.py'))==x['source_sha256'],k
if len(sys.argv)==1:
    print('Stage scripts verified. To run on supplied inputs: python run_local.py WORKSPACE')
    sys.exit(0)
base=Path(sys.argv[1]).resolve()
for name,sha in read('inputs.json').items():
    p=base/name
    if not p.is_file() or digest(p)!=sha:raise SystemExit('Missing or changed input: '+name)
for tmp in ('map.csv','meta.csv','int.npz','scale.npz'):
    if (base/'D139'/tmp).exists():raise SystemExit('Use a new private workspace.')
for name in ('audit','norm','ger','bio'):
    dest=base/'output'/name
    dest.mkdir(parents=True,exist_ok=False)
    (dest/'results').mkdir()
    (dest/'parameters.yaml').write_text('{}')
    pr=dest/'code_snapshot/05_analysis/D139/PROTOCOL.md'
    pr.parent.mkdir(parents=True)
    pr.write_bytes((here/'Protocol.md').read_bytes())
    subprocess.run([sys.executable,'-B',str(here/(name+'.py'))],cwd=dest,check=True,
        env={**os.environ,'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    for f in (dest/'results').glob('*.csv'):
        ref=here/'aggregates'/(name+'_'+f.name)
        print(name,f.name,'byte match' if digest(ref)==digest(f) else 'inspect numerical precision or line endings')

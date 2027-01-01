"""Validate the fixed v2.2 snapshot and report re-execution differences.
Run with python -B replay.py v22_source data_directory v23_output
All v2.2 writes, including the two legacy EXP-042 targets, are confined to a staging tree.
"""
import argparse,hashlib,importlib.util,importlib.metadata,json,os,sys,subprocess,tempfile,re,platform
from pathlib import Path
def check(cond,msg):
    if not cond: raise ValueError(msg)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def diff(a,b,path=''):
    if isinstance(a,dict) and isinstance(b,dict):
        check(a.keys()==b.keys(),'different keys '+path)
        for k in a:yield from diff(a[k],b[k],path+'.'+k)
    elif isinstance(a,list) and isinstance(b,list):
        check(len(a)==len(b),'different lengths '+path)
        for i,(p,q) in enumerate(zip(a,b)):yield from diff(p,q,path+'.'+str(i))
    elif a!=b:
        if path.endswith('.elapsed_sec'):yield 'time'
        elif path.endswith('.path') and isinstance(a,str) and isinstance(b,str) and Path(a).name==Path(b).name:yield 'location'
        elif path in ('.provenance.numpy','.provenance.scipy'):yield 'version'
        elif path.endswith(('.warning','.basis')) and re.sub(r' \(AGENTS\.md rule [0-9]+\)','',a)==b:yield 'text'
        else:raise ValueError('unexplained change '+path+' '+str((a,b))[:110])
def validate(src,data,old):
    record=json.loads((src/'data_manifest.json').read_text())
    package=record['optional_packages'][0]
    check(importlib.metadata.version('kinase-library')==package['version'],'KL version')
    kl=Path(importlib.util.find_spec('kinase_library').origin).parent
    for k,v in old.items():check(digest(src/k)==v,'snapshot mismatch '+k)
    assets={}
    for folder,entries in [(data,record['files']),(kl,package['bundled_assets'])]:
        for f in entries:
            path=folder/f['relative_path']
            check(digest(path)==f['sha256'],f['relative_path'])
            assets[f['relative_path']]=f['sha256']
    return assets
def compare(src,rr):
    result={}
    for f in sorted((src/'results').glob('exp*.json')):
        x=json.loads(f.read_text()); y=json.loads((rr/f.name).read_text())
        changes=list(diff(x,y))
        result[f.name]={'other_differences':{k:changes.count(k) for k in sorted(set(changes))},'unexplained':0}
    check(len(result)==15,'expected 15 experiment summaries')
    return result
def main():
    ap=argparse.ArgumentParser()
    for arg in ['source','data','output']:ap.add_argument(arg,type=Path)
    args=ap.parse_args()
    src,data,out=[q.resolve() for q in (args.source,args.data,args.output)]
    check(sys.flags.optimize==0,'assertions must be enabled')
    here=Path(__file__).resolve().parent
    old=json.loads((here/'snapshot.json').read_text())
    assets=validate(src,data,old)
    out.mkdir(parents=True,exist_ok=True)
    for name in ['recount.json','replay.json']:
        check(not (out/name).exists(),'use a new empty output directory')
    with tempfile.TemporaryDirectory(prefix='cdl006_') as tmp:
        run=Path(tmp).resolve()
        (run/'data').mkdir()
        for sub in ['external','alphafold_kinome']:(run/'data'/sub).symlink_to(data/sub,target_is_directory=True)
        rr=run/'results';rr.mkdir()
        env=dict(os.environ,AFK_DATA_ROOT=str(run/'data'),AFK_RESULTS_ROOT=str(rr),AFK_AUDIT_ROOT=str(src),PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MPLCONFIGDIR=str(run/'mpl'))
        proj=src/'scripts'
        for k in ['020_','020b','028','032','033','034','035','036','037','038','039','040','041','042','043']:
            s,=proj.glob('run_exp'+k+'*.py')
            check('scripts/'+s.name in old,'unverified file')
            print(s.name,flush=True)
            interpreter=sys.executable if k=='043' else os.environ.get('CDL_STATS_PYTHON',sys.executable)
            subprocess.run([interpreter,'-B',str(s)],cwd=run,env=env,check=True,stdout=subprocess.DEVNULL)
        summary=compare(src,rr)
        stats=os.environ.get('CDL_STATS_PYTHON',sys.executable)
        stats_ver=json.loads(subprocess.check_output([stats,'-c','import json,platform,numpy,scipy; print(json.dumps([platform.python_version(),numpy.__version__,scipy.__version__]))'],text=True))
        subprocess.run([stats,'-B',str(here/'verify_counts.py'),str(src),str(run/'recount.json')],env=env,cwd=run,check=True)
        check((run/'recount.json').read_bytes()==(here.parent/'results'/'recount.json').read_bytes(),'recount changed')
        (out/'recount.json').write_bytes((run/'recount.json').read_bytes())
        report={'baseline':'faa63188958276c62b653aec788a4d1792ed1fe0','python':platform.python_version(),
          'other_experiments_and_recount':dict(zip(['python','numpy','scipy'],stats_ver)),
          'exp043_environment':{p:importlib.metadata.version(p) for p in ('numpy','scipy','pandas','kinase-library','pyarrow','openpyxl')},
          'input_sha256':assets,'compared':summary,'recount_sha256':digest(run/'recount.json')}
        (out/'replay.json').write_text(json.dumps(report,indent=2)+'\n')
        print('15 comparisons and v2.3 recount passed')
if __name__=='__main__':main()

"""Recompute TITAN from the deposited input set in an isolated, timestamped tree.
Default replay has no internet dependency on the reference workstation.
"""
import argparse,datetime,json,os,platform,shutil,subprocess,sys,time,hashlib,traceback
from pathlib import Path
R=Path(__file__).resolve().parent
def now():
    return datetime.datetime.now(datetime.timezone.utc)
def checksum(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def initialise():
    win=platform.system()=='Windows'
    base=R/'work/cache'
    tmp=R/'work/tmp'
    tmp.mkdir(exist_ok=True,parents=True)
    for k in ('TEMP','TMP','TMPDIR'):os.environ[k]=str(tmp)
    for k,v in dict(PIP_CACHE_DIR='pip',UV_CACHE_DIR='uv',HF_HOME='huggingface',HF_HUB_CACHE='huggingface/hub',HF_DATASETS_CACHE='huggingface/datasets',HF_XET_CACHE='huggingface/xet',HF_ASSETS_CACHE='huggingface/assets',TORCH_HOME='torch',ZIG_GLOBAL_CACHE_DIR='zig',PLAYWRIGHT_BROWSERS_PATH='ms-playwright').items():
        os.environ[k]=str(base/v)
    for k,v in dict(MPLCONFIGDIR='mpl',ZIG_LOCAL_CACHE_DIR='zig',CUDA_CACHE_PATH='cuda',XDG_CACHE_HOME='cache',NUMBA_CACHE_DIR='numba',CUPY_CACHE_DIR='cupy').items():
        os.environ[k]=str(R/'work'/v)
    os.environ.update(TITAN_ROOT=str(R),PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PIP_DISABLE_PIP_VERSION_CHECK='1')
    os.environ.pop('TITAN_OUTPUT',None)
    os.environ.pop('TITAN_3D',None)
    os.chdir(R)
def choose_acceleration():
    if sys.platform!='win32' or not shutil.which('nvidia-smi'):return False
    try:
        import numpy as np,importlib.util
        return bool(np._core._multiarray_umath.__cpu_features__['AVX512F'] and importlib.util.find_spec('ziglang') and any(Path(sys.prefix).glob('Lib/site-packages/nvidia/cu*/bin/**/nvrtc64*.dll')) and importlib.util.find_spec('capstone'))
    except Exception:return False
def need_install():
    import importlib.util as u
    return [m for m in 'numpy scipy pandas PIL openpyxl trimesh networkx shapely matplotlib fontTools brotli skfem pypdf lxml psutil'.split() if not u.find_spec(m)]
def setup():
    py=R/('work/env/Scripts/python.exe' if os.name=='nt' else 'work/env/bin/python')
    if not py.is_file():subprocess.check_call([sys.executable,'-m','venv',str(R/'work/env')])
    subprocess.check_call([str(py),'-m','pip','install','-r','requirements-core.txt'])
    return subprocess.call([str(py),'-B','-X','utf8',str(__file__),*[x for x in sys.argv[1:] if x!='--setup']])
def check_locks():
    audit={}
    for i in range(1,13):
        directory=R/'history'/f'freeze_v{i}'
        p=directory/'LOCK.json'
        data=json.loads(p.read_bytes())
        for f,h in data['files'].items():
            q=(R if i==1 else directory)/f.replace('\\','/')
            if checksum(q)!=h:raise ValueError('Changed checkpoint '+str(q))
        audit[str(i)]={'lock_sha256':checksum(p),'entries':len(data['files']),'utc':data.get('utc',data.get('locked_utc'))}
    return audit
def store(dst,data):
    tmp=dst.with_suffix('.new')
    tmp.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    tmp.replace(dst)
def main():
    initialise()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--setup',action='store_true',help='install pinned CPU dependencies in a new local virtual environment')
    opt=parser.add_mutually_exclusive_group()
    opt.add_argument('--cpu',action='store_true',help='select the portable NumPy scan')
    opt.add_argument('--accelerated',action='store_true',help='require native AVX-512 and CUDA on Windows')
    parser.add_argument('--resume',metavar='RUN_ID',help='continue a replay by its folder name')
    parser.add_argument('--verify',action='store_true',help='check reference predictions, physics, and archive hashes without recalculating')
    parser.add_argument('--tables-only',action='store_true',help='skip the graphical products')
    a=parser.parse_args()
    if a.setup:return setup()
    if sys.flags.optimize:raise RuntimeError('Run without -O. Assertions are required.')
    missing=need_install()
    if missing:raise RuntimeError('Missing modules '+str(missing)+'. Use --setup for Python 3.12 or install requirements-core.txt.')
    locks=check_locks()
    print('Verified',sum(q['entries'] for q in locks.values()),'entries across',len(locks),'frozen snapshots.',flush=True)
    if a.verify:return subprocess.call([sys.executable,'-u','tests/verify.py'])
    import psutil
    from src.memory_stats import sample,workers
    user_max=int(os.environ.get('TITAN_WORKERS','12'))
    base=R/'work/replays'
    name=a.resume or now().strftime('%Y%m%dT%H%M%S_%fZ')
    if not name or any(not c.isalnum() and c!='_' for c in name):raise ValueError('Invalid run ID')
    out=base/name
    if out.parent.resolve()!=base.resolve() or out.resolve().parent!=base.resolve():raise ValueError('Invalid replay path')
    log=out/'status.json'
    accelerated=a.accelerated or (not a.cpu and choose_acceleration())
    steps='geometry axis mechanics predict holdout inverse motion theory solid network response gait jointwork coupled competition mount robust_work contacts continuous_work elastica packing boundaries allocation active budget faces tetra_chain alignment ostrich silhouette outline_tet force_landscape edge_work bridge acceleration bilateral bilateral_tet restlength rest_tet atlas_fields parity parity_check parity_thin movement_search movement_choice movement_margin'.split()
    steps+=['global_scan' if accelerated else 'portable_scan']
    if not a.tables_only:steps+=['lab_data','pack_lab','plates','supplement_plates']
    steps+=['verify']
    if a.resume:
        info=json.loads(log.read_bytes())
        if info['steps']!=steps:raise ValueError('Select the same device and targets as the original replay.')
        done={x['script']:x for x in info['runs'] if x.get('exit')==0}
    else:
        out.mkdir(exist_ok=False,parents=True)
        info={'utc':now().isoformat(),'folder':name,'steps':steps,'runs':[],'locks':locks,'platform':platform.platform(),'python':sys.version,'accelerated':bool(accelerated)}
        done={}
    os.environ['TITAN_OUTPUT']=str(out)
    info['complete']=False
    store(log,info)
    print('Replay',name,'\n',out,'\nDevice',('CUDA + AVX-512' if accelerated else 'NumPy CPU'),flush=True)
    for i,k in enumerate(steps):
        path=R/('tests' if k=='verify' else 'src')/(k+'.py')
        if k in done and k!='verify':
            if checksum(path)!=done[k]['sha256']:raise ValueError('A completed stage changed. Start a fresh replay.')
            continue
        task=[sys.executable,'-B','-u',str(path)]
        if k=='verify' and a.tables_only:task+=['--tables-only']
        dest=out/(f'{i+1:02}_{k}.log')
        print(f'{i+1:02}/{len(steps)}  {k:20s}',end='',flush=True)
        state=sample()
        limit=workers(k,state,user_max)
        proc_env=os.environ.copy()
        proc_env['TITAN_WORKERS']=str(limit)
        rec=dict(script=k,sha256=checksum(path),utc=now().isoformat(),resource_start=state,worker_limit=limit)
        info['runs'].append(rec)
        store(log,info)
        start=time.monotonic()
        rss,nchild=0,0
        with dest.open('ab') as fd:
            sub=subprocess.Popen(task,cwd=R,env=proc_env,stdout=fd,stderr=subprocess.STDOUT)
            try:proc=psutil.Process(sub.pid)
            except psutil.Error:proc=None
            while sub.poll() is None:
                if proc is not None:
                    try:
                        procs=[proc]+proc.children(recursive=True)
                        nchild=max(nchild,len(procs))
                        rss=max(rss,sum(q.memory_info().rss for q in procs))
                    except psutil.Error:pass
                try:sub.wait(.25)
                except subprocess.TimeoutExpired:pass
        rec['resource_end']=sample()
        rec.update(exit=sub.returncode,wall_s=time.monotonic()-start,peak_summed_rss_MiB=rss/1048576,max_processes=nchild)
        store(log,info)
        print(f" {rec['wall_s']:7.2f} s   {rec['peak_summed_rss_MiB']:6.0f} MiB",flush=True)
        if sub.returncode:
            print(dest.read_text(encoding='utf-8',errors='replace')[-2600:])
            print('Log',dest,'\nResume with --resume',name,'and the same device and target flags.')
            return sub.returncode
    info['complete']=True
    info['finished_utc']=now().isoformat()
    store(log,info)
    print('PASS. Results and comparisons are in',out)
    return 0
if __name__=='__main__':sys.exit(main())

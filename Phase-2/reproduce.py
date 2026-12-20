"""PROJECT TITAN II. Numerical replication from archived public inputs.
No writes to the released results. Only --fetch and --setup can access the network.
"""
import os,sys,re,datetime as dt,json,hashlib,subprocess,argparse,time,threading,shutil,importlib.util
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parent
W=R/'work'
SRC=R/'src'
def now():return dt.datetime.now(dt.timezone.utc)
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def environment():
 t=W/'tmp';t.mkdir(exist_ok=True,parents=True)
 cache=W/'cache'
 for name,leaf in dict(PIP_CACHE_DIR='pip',UV_CACHE_DIR='uv',HF_HOME='huggingface',HF_HUB_CACHE='huggingface/hub',HF_DATASETS_CACHE='huggingface/datasets',HF_XET_CACHE='huggingface/xet',HF_ASSETS_CACHE='huggingface/assets',TORCH_HOME='torch',PLAYWRIGHT_BROWSERS_PATH='ms-playwright').items():os.environ[name]=str(cache/leaf)
 for k in ['TEMP','TMP','TMPDIR']:os.environ[k]=str(t)
 for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','PYTHONUTF8','PYTHONDONTWRITEBYTECODE','PIP_DISABLE_PIP_VERSION_CHECK']:os.environ[k]='1'
 for k,v in [('MPLCONFIGDIR','mpl'),('CUDA_CACHE_PATH','cuda'),('PYTHONPYCACHEPREFIX','pycache'),('XDG_CACHE_HOME','cache')]:os.environ[k]=str(W/v)
 if (W/'lib').is_dir():
  sys.path.insert(0,str(W/'lib'));os.environ['PYTHONPATH']=str(W/'lib')
 os.environ.pop('TITAN_OUT',None);os.environ.pop('TITAN_KERNEL',None)
def setup():
 import venv
 v=W/'env'
 p=v/('Scripts/python.exe'if os.name=='nt'else'bin/python')
 if not p.exists():venv.EnvBuilder(with_pip=True).create(v)
 subprocess.run([p,'-B','-m','pip','install','-r',R/'requirements-core.txt'],check=True)
 return subprocess.call([p,'-B','-u',__file__,*[a for a in sys.argv[1:]if a!='--setup']])
def verify():
 import hashlib
 f=R/'CHECKSUMS.sha256'
 if f.exists():
  rows=f.read_text(encoding='utf8').splitlines()
  for line in rows:
   h,p=line.split('  ',1);p=R/p
   if not p.is_file()or sha(p)!=h:raise RuntimeError(f'Integrity check failed for {p}')
  print(len(rows),'file checksums verified')
 subprocess.run([sys.executable,'-B',SRC/'lock.py'],check=True,cwd=R)
 subprocess.run([sys.executable,'-B',R/'tests/claims.py'],check=True,cwd=R)
def inputs(args):
 home=Path(args.model_dir or os.environ.get('TITAN_MODEL_DIR','I:/3D模型/PROJECT TITAN/2026-12-18_v2'if os.name=='nt'and Path('I:/3D模型').exists()else W/'reference')).resolve()
 os.environ['TITAN_MODEL_DIR']=str(home)
 print('Public inputs:',home/'Source')
 check=[home/'Source/M3'/('M3_'+str(k)+'.zip')for k in [*range(44,49),705,706,1082]]+[home/'Source/YPM57100'/('YPM_57100_'+v+'_CT_DICOM.zip')for v in ('D9-D12_S1','sacrum')]
 if any(not f.exists()for f in check) and not args.fetch:
  raise SystemExit('Raw archives absent. Read evidence/Licences.md. Supply --model-dir PATH with Source/M3 and Source/YPM57100 or use --fetch for approved noncommercial research. --quick works offline.')
 for name in ['archive_ct','archive_m3']:
  subprocess.run([sys.executable,'-B',SRC/(name+'.py'),*(['--south']if name=='archive_m3'else [])],cwd=R,check=True)
 return home
def replay(args,home):
 accelerated=args.accelerate
 if args.auto and not args.cpu:
  if os.name=='nt' and importlib.util.find_spec('ziglang') and importlib.util.find_spec('capstone')and shutil.which('nvidia-smi'):
   try:
    dev=subprocess.check_output(['nvidia-smi','--query-gpu=name','--format=csv,noheader'],text=True)
    model=subprocess.check_output(['powershell.exe','-NoProfile','-NonInteractive','-Command','(Get-CimInstance Win32_Processor).Name'],text=True)
    accelerated='RTX 5090'in dev and '9950X'in model
   except (OSError,subprocess.SubprocessError):pass
 cfg=dict(accelerate=accelerated,jobs=args.jobs,raw=str(home),python=sys.version.split()[0])
 new=['plate_trace','trace_bounds','trace_direct','share_bound','aperture','aperture_mech','remap','spine_profiles','optical','optical_bounds','mutual','mutual_load','mass_bounds','pelvic_bound','pelvic_direct','check_shared']
 geometry=['view_profiles','view_elastic','breadth','breadth_check','same_layout','exchange','exchange_check','bridge_width','bridge_check']
 paths=['body_path','path_drive','chain_test','path_check','gravity_width','slope_test','smooth_proof','smooth_direct','turning','turn_check']
 heights=['junction','junction_check','window','window_check','entry_map','budget_window','budget_check']
 scripts=new+geometry+paths+heights+['window_screen']+['view_controls']+['archive_ct','archive_m3','prism','sections','anatomy','m3_cut','volume','labelcheck','support3d','perturb','alternate','stretch','survey','iso3','fragment','quadratic','pair2d','hetero','dorsal','fragment_chain','cadaver','morphometry','trunk','terminal','transfer','identified','ports','tilt','counter','hardware','sweep','whole','outside','base_score','service','pathways','driven','engagement','ark_outline','bedding','south','increment','forcing','interfaces','flexpads','padlaw','spacing','cleft','two_levels','allocation','localize','challenge','entry','paired','proof_inputs','exact_dp','passive_certificate','frontier','uniform_cert','parallel','passive_direct','height_surface','bernstein','continuous_dp','continuous_checks','var_support','ceiling_curves','total_ceiling','continuum_direct']
 cfg['code']={p:sha(SRC/(p+'.py')) for p in scripts};cfg['code']['tangent.h']=sha(SRC/'tangent.h')
 cfg['inputs']={p.relative_to(R).as_posix():sha(p) for p in (R/'data').rglob('*')if p.is_file()and p.suffix in ['.csv','.npz','.json','.png']}
 cfg['inputs'].update({p.relative_to(R).as_posix():sha(p)for p in (R/'probe/input').iterdir()if p.is_file()})
 cfg['inputs'].update({p.relative_to(R).as_posix():sha(p)for p in (R/'views/input').iterdir()if p.is_file()})
 cfg['inputs'].update({p.relative_to(R).as_posix():sha(p)for p in (R/'pathways/input').iterdir()if p.is_file()})
 tag=args.resume or now().strftime('%Y%m%dT%H%M%S%fZ')
 if not re.fullmatch(r'[A-Za-z0-9_-]{1,80}',tag):raise SystemExit('Invalid resume ID')
 out=W/'replays'/tag
 out.mkdir(parents=True,exist_ok=bool(args.resume))
 for sub in ['results','work/qa','work/kernel60/results','logs','work/tmp','work/ct']:(out/sub).mkdir(parents=True,exist_ok=True)
 status=out/'status.json';lock=threading.Lock()
 if args.resume:
  data=json.loads(status.read_bytes())
  if data['config']!=cfg:raise RuntimeError('Inputs or code changed. Start a new replay.')
 else:data=dict(start=now().isoformat(),config=cfg,steps={},complete=False)
 print('Replay',tag,'/ workers',args.jobs,'/ accelerated sweep',accelerated,flush=True)
 def update():
  p=status.with_suffix('.tmp');p.write_text(json.dumps(data,indent=2),encoding='utf8');p.replace(status)
 update()
 def step(script,more='',name=None,kernel='B40s'):
  key=name or script
  with lock:
   if data['steps'].get(key,{}).get('exit')==0:
    print('  reused',key,flush=True);return
  taskout=out if kernel=='B40s'else out/'work/kernel60'
  env={**os.environ,'TITAN_OUT':str(taskout),'TITAN_KERNEL':kernel,'TITAN_WORKERS':str(args.jobs),'TITAN_JOBS':str(args.jobs)}
  for label in ('TMP','TEMP','TMPDIR'):env[label]=str(out/'work/tmp')
  path=out/'logs'/(key+'.log')
  start=time.perf_counter()
  print('  started',key,flush=True)
  cmd=[sys.executable,'-B','-u',SRC/(script+'.py'),*more.split()]
  with path.open('w',encoding='utf8') as f:
   proc=subprocess.run(cmd,env=env,cwd=out,stdout=f,stderr=subprocess.STDOUT)
  entry=dict(seconds=round(time.perf_counter()-start,3),exit=proc.returncode,finish=now().isoformat())
  with lock:data['steps'][key]=entry;update()
  print('  finished',key,entry['seconds'],'s',flush=True)
  if proc.returncode:
   print(path.read_text(encoding='utf8',errors='replace')[-1200:])
   raise RuntimeError('Stage '+key+' failed. See '+str(path))
 def chain():
  for x in ['anatomy','prism','terminal','transfer','cadaver','trunk','morphometry','identified','tilt','service','pathways','driven','engagement','ark_outline','bedding','fragment','quadratic','pair2d','fragment_chain','hetero','dorsal']:step(x)
  step('sweep','--check','equations')
  step('sweep','--accelerate'if accelerated else '')
  step('counter')
  step('height_surface')
  step('continuous_dp')
  for x in new[:-1]:
   if x!='aperture':step(x)
  for job in geometry:step(job)
  for job in paths+heights:step(job)
 def axial():
  for k in ['B40s','B60s']:step('volume','D9-D12_S1 sacrum',k,k)
  step('sections');step('labelcheck');step('m3_cut','--score')
  step('support3d','--pilot','Epilot')
  for x in ['support3d','perturb','alternate','stretch','survey','whole']:step(x)
  step('whole','--n 96','fine')
  step('whole','--n 76 --shift .30','shift')
  step('base_score','--extra')
  step('outside','--run')
  step('outside','--shift','outside_shift')
 if args.serial:chain();axial()
 else:
  with ThreadPoolExecutor(2)as pool:
   a=pool.submit(chain);b=pool.submit(axial)
   a.result();b.result()
 step('ports')
 for job in ['south','increment','forcing','interfaces','flexpads','padlaw','spacing','cleft']:step(job)
 step('check_shared');step('view_controls')
 for job in ['two_levels','allocation','localize','challenge','entry','paired']:step(job)
 step('paired','--nest','nested');step('proof_inputs');step('exact_dp')
 for job in ['passive_certificate','frontier','uniform_cert','parallel','passive_direct']:step(job)
 for job in ['continuous_checks','var_support','ceiling_curves','total_ceiling','continuum_direct']:step(job)
 subprocess.run([sys.executable,'-B',R/'tests/compare.py',out],check=True,cwd=R)
 data.update(complete=True,finish=now().isoformat());update()
 print('Verified numerical reproduction in',out,flush=True)
def main():
 environment()
 parser=argparse.ArgumentParser(description=__doc__)
 modes=parser.add_mutually_exclusive_group()
 for arg in ['verify','quick','full']:modes.add_argument('--'+arg,action='store_true')
 mode=parser.add_mutually_exclusive_group()
 mode.add_argument('--cpu',action='store_true')
 mode.add_argument('--accelerate',action='store_true',help='Recorded CUDA and AVX-512 host only')
 parser.add_argument('--setup',action='store_true',help='Install pinned CPU libraries to local work/env')
 parser.add_argument('--fetch',action='store_true',help='Retrieve missing public archives for non-commercial research only')
 parser.add_argument('--serial',action='store_true',help='Run the two numeric queues serially')
 parser.add_argument('--jobs',type=int,default=5,help='Workers per parallel queue, 1–10')
 parser.add_argument('--model-dir');parser.add_argument('--resume',help='Replay folder ID')
 args=parser.parse_args();args.auto=not args.cpu and not args.accelerate
 if not 1<=args.jobs<=10:parser.error('jobs out of range')
 if args.setup:return setup()
 if not __debug__:raise SystemExit('Run without -O for active validity checks.')
 if args.verify or args.quick:verify()
 if args.quick:
  subprocess.run([sys.executable,'-B',R/'tests/quick.py'],check=True,cwd=R)
 if not (args.verify or args.quick):replay(args,inputs(args))
 return 0
if __name__=='__main__':sys.exit(main())

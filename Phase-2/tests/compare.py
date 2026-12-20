"""Full table comparison. Keep machine-specific timing, graphics and optional illustration extraction separate."""
from pathlib import Path
import numpy as np,pandas as pd
import json,sys,hashlib
R=Path(__file__).resolve().parents[1]
ref=R/'results'
def compare(out):
 o=Path(out)/'results';report={'pass':False,'failures':[],'tables':{},'excluded':[],'input':str(Path(out).name)}
 def difference(tag,x,y,info):
  x=np.asarray(x);y=np.asarray(y)
  assert x.shape==y.shape,(tag,'shape')
  info['entries']+=int(x.size)
  if x.dtype.kind not in 'iuf' or y.dtype.kind not in 'iuf':
   u=x.astype(str);v=y.astype(str)
   if not np.array_equal(u,v):raise ValueError((tag,'category',np.where(u!=v)[0][:5].tolist()))
   return
  x=x.astype(float);y=y.astype(float)
  good=np.isfinite(x)
  if not np.array_equal(good,np.isfinite(y))or not np.array_equal(x[~good],y[~good],equal_nan=True):
   raise ValueError((tag,'missing or nonfinite'))
  if not np.any(good):return
  x=x[good];y=y[good]
  delta=abs(x-y)
  # Solve diagnostics can be noisy in relative units as they approach round-off.
  diag=any(s in tag for s in ['resid','relres','equilibrium','recip','err','moment_error','max_res','max_abs','max_force','max_moment','tangent_check','_balance','_kkt','clearance_viol','max_scaled','cnorm'])
  # These new columns summarize residuals that are separately required to be small.
  if f.parent.name=='probe' and tag in ('scaled','relative','energy','absolute','node_N','reciprocity'):diag=True
  if f.parent.name=='views' and tag in ('relative','node_N','cross','reciprocity','force_error_N','absolute','scaled'):diag=True
  if f.parent.name=='pathways' and tag in ('rel','relative','node_N','work_balance','residual','reciprocity'):diag=True
  if f.parent.name=='junction' and tag in ('moment','energy','gap','node_N','reciprocity','identity','balance'):diag=True
  floor=2.e-7 if diag else 2.e-10
  if not diag and np.max(abs(x))>0. and np.max(abs(x))<.01:floor=max(3.e-18,np.max(abs(x))*2.e-8)
  sigma=delta/(floor+3.e-6*abs(x))
  k=sigma.argmax()
  if float(sigma[k])>info['tolerance_ratio']:
   info.update(worst=tag,tolerance_ratio=float(sigma[k]),abs_at_worst=float(delta[k]),ref=float(x[k]),replay=float(y[k]))
  info['max_abs']=max(info['max_abs'],float(delta.max()))
  if sigma[k]>1.:raise ValueError((tag,'error',x[k],y[k],sigma[k]))
 def nested(k,x,y,info):
  if isinstance(x,dict):
   assert x.keys()==y.keys(),(k,'keys')
   for m,t in x.items():nested(k+'.'+m,t,y[m],info)
  elif isinstance(x,list):
   assert len(x)==len(y)
   for i,t in enumerate(x):nested(k,t,y[i],info)
  else:difference(k,[x],[y],info)
 report['certificates']={}
 for f in sorted(ref.iterdir())+sorted((R/'extension').iterdir())+sorted((R/'robust').iterdir())+sorted((R/'continuous').iterdir())+sorted((R/'probe').iterdir())+sorted((R/'views').iterdir())+sorted((R/'pathways').iterdir())+sorted((R/'junction').iterdir()):
  if f.parent.name in ('continuous','probe','views','pathways','junction')and f.suffix=='.json':
   # Fractions and adaptive subdivisions are regenerated from the replay's
   # serialized operators, then cross-checked by the per-stage claim tests.
   rel=f.relative_to(R)
   q=o.parent/rel
   if not q.is_file():
    report['failures'].append('Missing certificate '+str(rel));continue
   report['certificates'][rel.as_posix()]={'byte_equal':f.read_bytes()==q.read_bytes(),'verification':'continuous_claims' if f.parent.name=='continuous'else 'views_claims' if f.parent.name=='views' else 'pathway_claims' if f.parent.name=='pathways' else 'junction_claims' if f.parent.name=='junction' else 'probe_claims'}
   report['excluded'].append(rel.as_posix()+' (proof and witness checks)')
   continue
  if f.name in ['sweep_info.json','sweep_time.csv','devices.json','device_precision.csv','device_timing.csv','avx512_listing.txt'] or f.name.startswith(('Illustration_',)):
   report['excluded'].append(f.name);continue
  if f.suffix not in ('.json','.npz','.csv'):continue
  if f.name in ['certificate.json','frontier_exact.json','uniform_exact.json']:
   report['excluded'].append(f.name+' (exact replay checked by passive_checks)');continue
  if f.name=='layout_proof.json':
   # Integer numerators depend on the exact last bit of the FE coefficients.
   # Recompute and compare them against the replay's own matrices in extended.py.
   report['excluded'].append('layout_proof.json (checked by exact_dp)');continue
  q=o.parent/f.relative_to(R);info={'entries':0,'max_abs':0.,'tolerance_ratio':0.}
  try:
   if f.suffix=='.json':
    nested(f.stem,json.loads(f.read_bytes()),json.loads(q.read_bytes()),info)
   elif f.suffix=='.npz':
    x=np.load(f);y=np.load(q)
    assert set(x.files)==set(y.files)
    for k in x.files:difference(k,x[k],y[k],info)
   else:
    a=pd.read_csv(f);b=pd.read_csv(q)
    assert set(a.columns)==set(b.columns),(set(a.columns)^set(b.columns))
    assert len(a)==len(b)
    for k in a.columns:difference(k,a[k].values,b[k].values,info)
    info['rows']=len(a)
   info['byte_equal']=f.read_bytes()==q.read_bytes()
  except Exception as e:
   report['failures'].append(f.name+': '+str(e)[:390])
  report['tables'][f.name]=info
 from subprocess import run
 if not report['failures']:
  v=run([sys.executable,'-B',R/'tests/claims.py',o],cwd=R)
  if v.returncode:report['failures'].append('claim tests failed')
 report['files']=len(report['tables'])
 report['entries']=sum(d['entries']for d in report['tables'].values())
 report['pass']=not report['failures']
 for s in report['failures'][:20]:print(s)
 dest=Path(out)/'comparison.json'
 dest.write_text(json.dumps(report,indent=2,allow_nan=False))
 print(report['files'],'tables,',report['entries'],'checked entries,',len(report['failures']),'differences outside tolerance')
 if not report['pass']:raise SystemExit(1)
if __name__=='__main__':compare(sys.argv[1])

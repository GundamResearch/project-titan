"""Independent regeneration of the sign certificates and multijoint checks."""
import sys,os,json,tempfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
def check(parent):
 folder=parent/'robust'
 get=lambda name:pd.read_csv(folder/(name+'.csv'))
 obj=lambda name:json.loads((folder/(name+'.json')).read_bytes())
 sub=get('single')
 assert len(sub)==36
 assert all(np.isfinite(sub.K)==(sub.gap==1))
 assert (sub.query('gap>1').limit_max<0).all()
 m=get('ceiling');assert m.crossed.eq(1).all()
 assert (m.sharp<m.limit_one).all()and (m.sharp>=m['first']).all()and (m['first']>m.simple).all()
 assert np.allclose(m.sharp,[18984.6804,18587.1299,19056.1913,18982.4082],rtol=3.e-6)
 f=get('frontier')
 assert f.resid.max()<1.e-9 and (f.groupby('grid').ceiling.diff().dropna()<0).all()
 e=get('exhaustive')
 assert e.query("kind=='single'").err.abs().max()<1.e-9 and e.err.min()>-1.e-9
 a=get('direct')
 assert len(a)==1644 and a.rel.max()<1.e-9 and a.balance.max()<1.e-8
 assert a.min_tension.min()>=-1.e-8 and (a.work>0).all()
 d=get('compare').query('level==1 and k==20000')
 assert (d.witness>0).all() and (d.uniform_same<0).all()
 # Certificates use the decimal and binary coefficients of the PARTICULAR replay.
 # Recalculate in a fresh output location and check exact numerator strings.
 os.environ['TITAN_OUT']=str(parent)
 import passive_certificate,frontier,uniform_cert
 work=ROOT/'work/tmp';work.mkdir(parents=True,exist_ok=True)
 with tempfile.TemporaryDirectory(dir=str(work)) as t:
  dest=Path(t)
  for script,key in [(passive_certificate,'certificate'),(frontier,'frontier_exact'),(uniform_cert,'uniform_exact')]:
   script.run(dest)
   assert obj(key)==json.loads((dest/(key+'.json')).read_bytes())
 for c in obj('certificate'):
  assert c['layouts']==c['grid']**8 and c['upper_delta_J']<0<c['witness_delta_J']
  assert [j['crossing'] for j in c['one_gap']]==[c['grid']]+[0]*8
 z=obj('frontier_exact')
 assert z['monotonicity']['exact_guaranteed'] and len(z['rectangles'])==6
 print('PASS  |  independent passive-support certificates, single-site exclusion, joint rectangles, explicit equilibrium and small grids')
if __name__=='__main__':check(Path(sys.argv[1]).resolve()if len(sys.argv)>1 else ROOT)


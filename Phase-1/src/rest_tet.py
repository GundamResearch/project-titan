"""Numerical replication using P2 tetrahedral compliance, force unknowns
and finite perturbations about the neutral posture. Separate from restlength.
"""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.optimize import root,brentq
from scipy.sparse.linalg import splu
from scipy.linalg import block_diag
from scipy.spatial.transform import Rotation
from outline_tet import assemble
from mechanics import loading,AP
from paths import *
from types import SimpleNamespace
def convert(arg):
 level,k,d=arg
 A,W,P=assemble(SimpleNamespace(**d),level)
 Y=W.toarray()
 U=splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A').solve(Y)
 C=Y.T@U
 e=np.max(abs(A@U-Y))
 assert e<1e-7
 return k,(C,P,e,A.shape[0])
def tensors(level):
 base=pd.read_csv(DATA/'outline_jobs.csv').query('case=="outline" and level==1')
 r=pd.read_csv(DATA/'mount_route.csv').iloc[0]
 jobs=[]
 for key in ['low','high']:
  jobs.append((level,(key,0),dict(x=r.x,z=r.z_arch_proxy,h=.9*(r.z_tip-r.z_arch_proxy)*(.4 if key=='low'else 1.),a=AP,slope=0.)))
  for p in base.query('route==@key').itertuples():
   jobs.append((level,(key,p.guide),p._asdict()))
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','10')),os.cpu_count()))as pool:return dict(pool.map(convert,jobs))
def calc(d,ext,key,b):
 ii=0 if ext else 1
 rec=[d[key,i]for i in range(ii,11)];n=len(rec)-1
 C=block_diag(*[z[0]for z in rec])
 p=np.stack([z[1][:,::2]for z in rec])
 ctr=b['joints'][ii:10,::2]
 a0=p[:-1,1]-ctr;b0=p[1:,0]-ctr
 L0=np.linalg.norm(b0-a0,axis=1);EA=540000.
 moment=loading(b,'short'if key=='low'else 'ligament')['M'][ii:10,1]
 def solve(q=None,fraction=None):
  R=Rotation.from_euler('y',(np.zeros(n)if q is None else q)[:,None]).as_matrix()[:,::2,::2]
  def residual(x,report=False):
   A=x.reshape(n,2)*1.e4
   B=-np.einsum('nji,nj->ni',R,A)
   f=np.zeros_like(p);f[:-1,1]=A;f[1:,0]=B
   u=(C@f.ravel()).reshape(p.shape)
   a=a0+u[:-1,1];b=b0+u[1:,0]
   tmp=np.einsum('nij,nj->ni',R,b)
   span=tmp-a
   length=np.linalg.norm(span,axis=1)
   e=span/length[:,None]
   torque=b[:,0]*B[:,1]-b[:,1]*B[:,0]
   arm=tmp[:,1]*e[:,0]-tmp[:,0]*e[:,1]
   if fraction is None:t=EA*np.maximum(length/(.97*L0)-1.,0.)
   else:t=moment*fraction/arm
   if report:return torque,1-length/(L0*(1+t/EA)),arm
   return (A-e*t[:,None]).ravel()/1.e4
  sol=root(residual,np.zeros(2*n),method='hybr',tol=1e-10)
  assert max(abs(residual(sol.x)))<1e-7
  return residual(sol.x,True)
 hold=solve()[0]
 K=[]
 for step in [2.e-6,1.e-6]:
  u=np.eye(n)*step
  K.append(np.stack([(solve(x)[0]-solve(-x)[0])/(2.*step) for x in u],axis=1))
 z=K[1]
 term=loading(b,'short')['M'][ii:10,1]
 compliance=term@np.linalg.solve(z,term)
 grad=solve(fraction=1e-6)[1]/1e-6
 def fun(t):return solve(fraction=t)[1].max()-.03
 hi=.001
 while fun(hi)<0:hi+=.005
 t=brentq(fun,0.,hi,xtol=1e-11)
 m,drop,arm=solve(fraction=t)
 assert max(abs(m-moment*t))<1.e-3 and arm.min()>0.
 return dict(route=key,pelvic_share=hold[0]/moment[0],min_share=min(hold/moment),max_share=max(hold/moment),
   compliance=float(compliance),min_eig=np.linalg.eigvalsh((z+z.T)/2).min(),tangent_symmetry=np.linalg.norm(z-z.T)/np.linalg.norm(z),
   step_difference=np.linalg.norm(z-K[0])/np.linalg.norm(z),negative_slopes=int((grad<0).sum()),min_slope=grad.min(),
   common_allow_slack=t,slack_mm=max(0.,np.max(-drop*L0))*1000,
   p2_dof=sum(r[3]for r in rec),max_node_N=max(r[2]for r in rec))
def main():
 b=dict(np.load(DATA/'mount_basis.npz'))
 out=[]
 for level in [0,1,2]:
  data=tensors(level)
  for case in ['outline','extended']:
   pair=[calc(data,case=='extended',key,b) for key in ('low','high')]
   ratio=pair[0]['compliance']/pair[1]['compliance']
   print(level,case,ratio,[x['common_allow_slack']for x in pair],flush=True)
   for z in pair:out.append(dict(name=case,level=level,force_gain=ratio,**z))
 df=pd.DataFrame(out)
 refs=pd.read_csv(RES/'restlength_uniform.csv').query('multiplier==1 and pre==.03 and rule=="area"')
 ratios=pd.read_csv(RES/'restlength_tangents.csv').query('multiplier==1 and pre==.03 and rule=="area" and k_joint==0 and load=="gravity"')
 inv=pd.read_csv(RES/'restlength_inverse.csv').query('multiplier==1 and pre==.03 and rule=="area" and cap==.03 and body=="native" and allow_slack')
 for p in df.itertuples():
  q=refs.query('name==@p.name and route==@p.route').iloc[0];r=ratios.query('name==@p.name').iloc[0]
  w=inv.query('name==@p.name and route==@p.route').iloc[0]
  df.loc[p.Index,'force_rel']=p.force_gain/r.force_gain-1
  df.loc[p.Index,'ratio_rel']=p.min_share/q.min_share-1
  df.loc[p.Index,'slack_rel']=p.common_allow_slack/w.balanced_fraction-1
  assert p.negative_slopes==w.negative_slopes and p.min_eig>0
 csvout(df,RES/'restlength_independent.csv')
 print(df.groupby('level')[['force_rel','ratio_rel','slack_rel','step_difference','tangent_symmetry']].agg(lambda m:max(abs(m))))
if __name__=='__main__':main()

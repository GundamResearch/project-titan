"""Relative and absolute shifts of one attachment on each of the two opposing
faces. Continuous patch work computed from condensed nodal face responses.
The same offsets and geometry are applied to both height alternatives.
"""
import numpy as np,pandas as pd,os,sys
from scipy.optimize import brentq
from scipy.sparse.linalg import splu
from scipy.sparse import coo_matrix
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from functools import lru_cache
from network import *
from faces import block_rect,weights
def columns(job):
 i,h=job;nx=5;ny=3;nz=max(10,int(np.ceil(h/.015)))
 K,_,xyz,off=block_rect(h,nx,ny,nz)
 idx=np.arange(len(xyz)).reshape(2*nz+1,2*ny+1,2*nx+1)
 wy=weights(ny,(0,1));row=[];col=[];vals=[]
 for s,ix in enumerate([0,-1]):
  for j,comp in enumerate([0,2]):
   for k in range(2*nz+1):
    row.extend(3*idx[k,:,ix]+comp)
    col.extend([4*k+2*s+j]*(2*ny+1));vals.extend(wy)
 B=coo_matrix((vals,(row,col)),shape=(len(xyz)*3,(2*nz+1)*4)).tocsc()[off:]
 solve=splu(K[off:,off:],permc_spec='NATURAL')
 C=np.hstack([B.T@solve.solve(B[:,j:j+20].toarray())for j in range(0,B.shape[1],20)])
 assert abs(C-C.T).max()/abs(C).max()<1.e-7
 return (C+C.T)/2
def make():
 b=read_basis()
 d=np.concatenate([net(b,h,'prism')['d']for h in (0,1)])
 with ProcessPoolExecutor(max_workers=min(8,int(os.getenv('TITAN_WORKERS','8'))))as pool:
  data=dict()
  for j,v in enumerate(pool.map(columns,enumerate(d))):
   data[str(j)]=v
   if (j+1)%7==0:print('surface',j+1,'/',len(d),flush=True)
 np.savez_compressed(DATA/'alignment.npz',**data)
 return data
class Surface:
 def __init__(self):
  b=read_basis();self.b=b
  self.g=[net(b,h,'prism') for h in [False,True]]
  d=np.load(DATA/'alignment.npz')
  self.cond=[d[str(j)].reshape(-1,4,d[str(j)].shape[0]//4,4) for j in range(28)]
  self.a=np.eye(13)
 @lru_cache(32000)
 def w(self,n,u):
  return weights(n,(.8-u,1-u))
 def face(self,h,high,shift_left,shift_right):
  # Average displacement at a uniform load footprint. All blocks are symmetric.
  a=self.cond[h+14*high]
  n=(a.shape[0]-1)//2
  wy=np.column_stack((self.w(n,shift_left),self.w(n,shift_right)))
  w=np.repeat(wy,2,axis=1)
  return np.einsum('aqbr,aq,br->qr',a,w,w,optimize=False)
 def one(self,high,xL,xR):
  g=self.g[high];d=g['d'];a=g['roots'].copy()
  c=a.copy();c[:,0]+=AP/2;c[:,2]+=(.90-xR)*d
  a[:,0]-=AP/2;a[:,2]+=(.90-xL)*d
  v=a[1:]-c[:-1];l=np.linalg.norm(v,axis=1);u=v/l[:,None]
  r=np.cross(a[1:]-self.b['joints'][:13],u)[:,1]
  assert np.min(r)>0.
  M=np.array([self.face(i,high,xL[i],xR[i])for i in range(14)])
  # Local extensions from the 3D elastic field under independent face loads
  U=u[:,::2]
  diag=np.sum(U*((M[:-1,2:,2:]+M[1:,:2,:2])@U[:,:,None])[:,:,0],axis=1)
  off=-np.einsum('ki,kij,kj->k',U[:-1],M[1:-1,:2,2:],U[1:])
  L=np.diag(diag)+np.diag(off,1)+np.diag(off,-1)
  return r,l,L,np.degrees(np.arctan2(v[:,2],v[:,0]))
 @lru_cache(maxsize=4096)
 def cases(self,kind,s,where=None):
  out=[]
  for high in [0,1]:
   shift=np.full(14,abs(s),float)if kind=='fraction'else abs(s)/1000/self.g[high]['d']
   if where is not None:shift[np.arange(14)!=where]=0.
   assert np.max(shift)<=.8
   out.append(self.one(high,shift*float(s<0.),shift*float(s>0.)))
  return out
 def calculate(self,kind,s,scheme,where=None):
  pair=self.cases(kind,s,where)
  data=[]
  for i,(r,l,L,theta)in enumerate(pair):
   ea=540000
   if scheme=='volume':ea*=pair[0][1].sum()/l.sum()
   if scheme=='conservative':ea=120000
   if scheme=='rigid':L=np.zeros_like(L)
   if scheme=='isolated':L=np.diag(np.diag(L))
   S=np.diag(l/ea)+L
   K=np.diag(r)@np.linalg.solve(S,np.diag(r))
   v=modes(13)[:,0]
   u=np.linalg.solve(S,r*v)
   data.append(dict(energy=energies(K),rigid_projection=float(np.sum(r**2*v**2*ea/l)),
    mean_abs_angle=np.mean(abs(theta)),link_fraction=float(np.sum(u*u*l/ea)/(v@K@v)),
    min_arm_m=min(r),max_abs_angle=max(abs(theta)),max_force_N_per_rad=max(abs(u))))
  lo,hi=data;ratios=hi['energy']/lo['energy']
  return dict(first=ratios[0],last=ratios[-1],rigid_gain=hi['rigid_projection']/lo['rigid_projection'],
      **{level+'_'+k:v for level,d in zip(('low','high'),data)for k,v in d.items() if k not in ['energy','rigid_projection']}),ratios
def main():
 if '--reuse'not in sys.argv:make()
 ss=Surface();rows=[];turn=[];singles=[];modal=[]
 for kind,step,total in [('fraction',.005,80),('mm',1.,65)]:
  x=np.arange(-total,total+1)*step
  for scheme in ['area','volume','conservative','rigid','isolated']:
   yi=[]
   for p in x:
    vals,q=ss.calculate(kind,p,scheme);yi.append(vals['first'])
    m=dict(scale=kind,scheme=scheme,signed_drop=p)
    rows.append(m|vals)
    if scheme in ['area','volume','conservative']:
     modal.extend([m|dict(pattern=k+1,gain=v)for k,v in enumerate(q)])
   for sgn in [-1,1]:
    below=lambda d:ss.calculate(kind,sgn*d,scheme)[0]['first']-1.
    z=np.array(yi)[total::sgn]-1.;v=np.arange(total+1)*step
    ids=np.where(z[:-1]*z[1:]<0)[0]
    roots=[brentq(below,v[i],v[i+1],xtol=1.e-10)for i in ids]
    turn.append(dict(scale=kind,scheme=scheme,lower_face='cranial'if sgn==1 else'caudal',aligned_gain=z[0]+1,
      first_root=min(roots,default=np.nan),root_count=len(roots),tested_until=total*step,limit_gain=z[-1]+1))
 for k,s in product(range(14),[-.2,.2]):
  vals,ratio=ss.calculate('fraction',s,'area',k)
  singles.append(dict(guide=k,drop=s,**vals))
 for r,n in [(rows,'alignment'),(turn,'alignment_crossings'),(singles,'alignment_point'),(modal,'alignment_modes')]:csvout(pd.DataFrame(r),RES/(n+'.csv'))
 # Agreement with independent discrete patches assembled in faces.py.
 test=pd.read_csv(RES/'face_patterns.csv').query("level==1 and scheme=='area'")
 err=[]
 for i,j,s in [(0,0,0.),(4,0,-.2),(0,4,.2),(5,0,-.4),(0,5,.4)]:
  a=test.query("caudal_patch==@i and cranial_patch==@j").sort_values('pattern')
  q=ss.calculate('fraction',s,'area')[1]
  err.extend(abs(q/a.gain.values-1))
 assert max(err)<1.e-8
 print('patch cross-check',max(err))
 print(pd.DataFrame(turn).query("scheme in ('area','volume','conservative')").round(4).to_string(index=False))
if __name__=='__main__':main()
"""Trilinear isoparametric elasticity in metres. Unit modulus in assembly, use C/E in SI.
x image right, y transverse, z dorsal. Spectral and balance audits before condensation.
"""
import os,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import product
from scipy.sparse import coo_matrix,tril
from scipy.linalg import block_diag
from sections import R,OUT,O,save,write
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor,as_completed
E=9.8e9
CORNERS=np.array(list(product([0,1],repeat=3)))
def elements(grid):
 shape=np.array(grid.shape)-1
 xx=np.arange(np.prod(shape)).reshape(shape)
 return np.column_stack([grid[i:i+shape[0],j:j+shape[1],k:k+shape[2]].ravel()for i,j,k in CORNERS])
def elastic(xyz,cells,nu=.30,modulus=None):
 la=nu/((1+nu)*(1-2*nu));mu=1/(2*(1+nu))
 D=block_diag(2*mu*np.eye(3)+la,mu*np.eye(3))
 d=(cells[:,:,None]*3+np.arange(3)).reshape(-1,24).astype('i')
 buf=np.zeros((len(cells),24,24))
 volume=0.;low=np.inf;high=0.
 for j in range(0,len(cells),1600):
  sl=slice(j,j+1600);X=xyz[cells[sl]];ne=len(X)
  h=2*CORNERS-1;B=np.zeros((ne,6,24))
  for u in h/np.sqrt(3.):
   val=np.prod(1+h*u,axis=1)/8
   local=val[:,None]*h/(1+h*u)
   J=X.transpose(0,2,1)@local
   det=np.linalg.det(J)
   assert det.min()>1e-19,(j,det.min())
   volume+=det.sum();low=min(low,det.min());high=max(high,det.max())
   a=local@np.linalg.inv(J)
   for k in range(3):B[:,k,k::3]=a[:,:,k]
   for r,(x,y)in enumerate([(0,1),(1,2),(0,2)]):
    B[:,3+r,x::3]=a[:,:,y];B[:,3+r,y::3]=a[:,:,x]
   weight=det if modulus is None else det*modulus(val@X,det)
   buf[sl]+=(B.transpose(0,2,1)@D@B)*weight[:,None,None]
 K=coo_matrix((buf.ravel(),(np.repeat(d,24,axis=1).ravel(),np.tile(d,(1,24)).ravel())),shape=(xyz.size,xyz.size)).tocsr()
 K.eliminate_zeros()
 return K,dict(volume_m3=volume,jac_min=low,jac_ratio=high/low)
def direct(A,rhs):
 import cvxopt as cv
 from cvxopt import cholmod
 L=tril(A,format='coo')
 M=cv.spmatrix(L.data,L.row.astype('i'),L.col.astype('i'),size=A.shape)
 U=cv.matrix(np.asfortranarray(rhs))
 cholmod.linsolve(M,U)
 return np.array(U)
def response(xyz,cells,F,roots,nu=.30,assembler=elastic,return_fields=False):
 K,stats=assembler(xyz,cells,nu)
 r=F.shape[-1]
 root=np.zeros(len(xyz),bool)
 # Condense rigid basal translations in x,z and rotation about y, one set per root.
 X=np.zeros((len(xyz),3,3*len(roots)))
 centres=[]
 for i,a in enumerate(roots):
  assert not root[a].any();root[a]=True
  ref=np.mean(xyz[a],axis=0)
  centres.append(ref)
  X[a,0,3*i]=1.;X[a,2,3*i+1]=1.
  X[a,:,3*i+2]=np.cross([0,1,0],xyz[a]-ref)
 fd=np.repeat(~root,3)
 X=X.reshape(K.shape[0],-1)
 G=F.reshape(-1,r)
 rhs=np.column_stack([G,-K@X])
 U=np.zeros_like(rhs);U[:,r:]=X
 U[fd]=direct(K[fd,:][:,fd],rhs[fd])
 res=K@U
 res[:,:r]-=G
 H=X.T@res[:,r:]
 R=X.T@res[:,:r]
 Q=G.T@U[:,r:]
 C=G.T@U[:,:r]
 rr=np.linalg.norm(res[fd],axis=0)/np.linalg.norm(rhs[fd],axis=0)
 equil=res[:,:r].copy();equil[fd]=0.
 equil+=G;net=equil.reshape(-1,3,r).transpose(0,2,1)
 ferr=np.max(abs(net.sum(0)));merr=np.max(abs(np.cross(xyz[:,None,:],net).sum(0)))
 cross=abs(Q+R.T).max()
 rec=abs(C-C.T).max()/abs(C).max()
 assert max(ferr,merr,cross,rec,rr.max())<1.e-6,(ferr,merr,cross,rec,rr)
 stats.update(cells=len(cells),dof=K.shape[0],residual=rr.max(),max_force=ferr,max_moment=merr,cross=cross,reciprocity=rec)
 C=(C+C.T)/2;H=(H+H.T)*.5
 assert np.linalg.eigvalsh(C)[0]>0
 base=C/E,R,H*E,np.array(centres),stats
 if return_fields:return (*base,U[:,:r].reshape(-1,3,r)/E,res[:,:r].reshape(-1,3,r))
 return base
def batch(worker,cases,tag,workers=4):
 store=OUT/'work'/('stages_'+tag)
 store.mkdir(parents=True,exist_ok=True)
 def file(c):return store/('_'.join(map(str,c))+'.json')
 errors=[]
 to_run=[c for c in cases if not file(c).exists()]
 if to_run:
  with ProcessPoolExecutor(int(os.getenv('TITAN_WORKERS',str(workers))))as pool:
   jobs={pool.submit(worker,c):c for c in to_run}
   for f in as_completed(jobs):
    c=jobs[f]
    try:data=f.result()
    except Exception as e:
     errors.append((c,str(e)[:200]));print('fail',c,str(e)[:200],flush=True);continue
    file(c).write_text(json.dumps(data,indent=2,default=lambda s:s.item(),allow_nan=False),encoding='utf8')
 if errors:raise RuntimeError((len(errors),errors[:2]))
 return [json.loads(file(c).read_bytes()) for c in cases]
def matrix_out(mat,prefix='c'):
 return {prefix+str(i)+str(j):mat[i,j] for i,j in zip(*np.triu_indices(len(mat)))}
def matrix_in(row,n=4,prefix='c'):
 return np.array([[row[prefix+str(min(i,j))+str(max(i,j))]for j in range(n)]for i in range(n)])
def layers(t,maxgap):
 # Keep all measured transitions and exact load boundaries, with common refinement.
 t=sorted(set(t))
 return np.r_[np.concatenate([np.linspace(x,y,int(np.ceil((y-x)/maxgap)),endpoint=False)for x,y in zip(t,t[1:])]),t[-1]]


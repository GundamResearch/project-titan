"""Axial continuum test on isolated, cropped surface meshes. Normalized length and modulus, no inference of material from CT."""
import os,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu,cg
from scipy.ndimage import label
from itertools import product
from concurrent.futures import ProcessPoolExecutor,as_completed
from m3_cut import windows,normal,ring,save,write,R,OUT
import shapely
from shapely.geometry import Polygon
from scipy.linalg import block_diag
CORNERS=np.array(list(product([0,1],repeat=3)))
def element(dx,nu=.30,young=1.):
 """Fully integrated linear hexahedron in 3D, coordinates (ML,AP,DV)."""
 lam=young*nu/((1+nu)*(1-2*nu));mu=young/(2*(1+nu))
 D=block_diag(2*mu*np.eye(3)+lam,mu*np.eye(3))
 V=np.prod(dx)
 K=np.zeros((24,24))
 for u in (2*CORNERS-1)/np.sqrt(3):
  h=2*CORNERS-1; v=np.prod((1+h*u)*.5,axis=1)
  a=(h*v[:,None]/((1+h*u)*.5))/dx
  b=np.zeros((6,24))
  for i in range(3):b[i,i::3]=a[:,i]
  for k,(i,j)in enumerate([(0,1),(1,2),(0,2)]):
   b[k+3,i::3]=a[:,j];b[k+3,j::3]=a[:,i]
  K+=b.T@D@b*(V/8.)
 assert np.max(abs(K-K.T))<1e-12
 return (K+K.T)*.5
def largest_connected(mask):
 b,n=label(mask)
 if n<=1:return mask
 counts=np.bincount(b.ravel());counts[0]=0
 return b==np.argmax(counts)
def profile(stem,n,shift=0.0,root=0.,axis_angle=0.):
 w=windows().loc[stem]
 t,size=normal(stem,w.start+root*(w.end-w.start),w.end)
 low=t.vertices[:,2];sel=t.vertices[low>-.02]
 # Preserve global axes for specimen orientation. Optional sweep rotates around DV only.
 if axis_angle:
  c=np.cos(axis_angle);s=np.sin(axis_angle)
  t.vertices=np.asarray(t.vertices)@np.array([[c,s,0],[-s,c,0],[0,0,1]])
  sel=t.vertices[low>-.02]
 limits=[];polys=[];weights=[]
 for i in range(n):
  z=(i+.5)/n
  q,count,frac=ring(t,z)
  if q is None:raise ValueError((stem,'open or missing cross section',i,n))
  pg=Polygon(q);assert pg.is_valid
  polys.append(pg);limits.append(pg.bounds);weights.append(frac)
 b=np.array(limits)
 widths=np.median(b[:,2:]-b[:,:2],axis=0)
 h=1./n
 # Variable aspect ratios keep several voxels across the narrowest dimension.
 pitch=np.maximum(np.minimum(h,widths/(n*.55)),widths/(n*2.45))
 start=b[:,:2].min(0)-pitch*(.75-shift)
 stop=b[:,2:].max(0)+pitch*1.2
 x=np.arange(start[0],stop[0],pitch[0])
 y=np.arange(start[1],stop[1],pitch[1])
 mask=np.stack([shapely.contains_xy(p,x[:,None],y[None,:])for p in polys],axis=-1)
 keep=largest_connected(mask)
 if not keep[:,:,0].any() or not keep[:,:,-1].any():raise ValueError((stem,'shaft discontinuous'))
 dx=np.r_[pitch,h]
 volume=np.mean([p.area for p in polys])
 return keep,dx,dict(volume_reference=volume,volume_ratio=keep.sum()*np.prod(dx)/volume,retained=keep.sum()/mask.sum(),min_ring_fraction=np.min(weights),length=size,shape_aspect=1/widths[1],width_ratio=widths[0]/widths[1])
def connect(mask,dx):
 elem=np.argwhere(mask)
 pts=elem[:,None,:]+CORNERS[None,:,:]
 # Sort for sparse locality with AP as slowest coordinate.
 a,b,c=mask.shape
 linear=(pts[:,:,1]*(c+1)+pts[:,:,2])*(a+1)+pts[:,:,0]
 ids,ind=np.unique(linear.ravel(),return_inverse=True)
 x=ids%(a+1);y=ids//(a+1)//(c+1);z=ids//(a+1)%(c+1)
 xyz=np.stack([x,y,z],axis=1)*dx
 return elem,xyz,ind.reshape(len(elem),8)
def faces(mask,elem,conn,xyz,dx,w,zones=((.7,.9),(.35,.55))):
 # Include only exposed AP extremes within w of the global extremes of each voxel row.
 # Equal projected resultant per unit height. Integrate over the exact clipped height.
 ids=-np.ones(mask.shape,dtype=int)
 ids[tuple(elem.T)]=np.arange(len(elem))
 F=np.zeros((len(xyz),3,4))
 for k in range(mask.shape[2]):
  sel=mask[:,:,k];ii=np.where(sel.any(axis=1))[0]
  if not len(ii):continue
  low=np.argmax(sel[ii],axis=1);high=sel.shape[1]-1-np.argmax(sel[ii,::-1],axis=1)
  width=high.max()-low.min()+1.
  for side,at in enumerate((low,high)):
   use=(at-low.min() if not side else high.max()-at)<=w*width
   g=ids[ii[use],at[use],k]
   assert len(g)>0 and np.min(g)>=0
   for order,(bottom,top) in enumerate(zones):
    a=max(bottom,k*dx[2]);b=min(top,(k+1)*dx[2])
    if b-a<1.e-10:continue
    dz=(b-a)/(top-bottom)
    zlocal=(a+b)/2/dx[2]-k
    for r,d in enumerate((1-zlocal,zlocal)):
     js=conn[g][:,(CORNERS[:,1]==side)&(CORNERS[:,2]==r)].ravel()
     np.add.at(F[:,1,2*order+side],js,((side*2-1)*d*dz/len(js)))
 assert np.allclose(F[:,1,:].sum(0),[-1,1,-1,1])
 assert np.allclose(np.abs(xyz[:,2]@F[:,1,:]),np.repeat(np.mean(zones,axis=1),2))
 return F.reshape(len(xyz)*3,-1)
def assemble(conn,xyz,dx):
 e=(conn[:,:,None]*3+np.arange(3,dtype=np.int32)).reshape(len(conn),24).astype(np.int32)
 i=np.repeat(e,24,axis=1).ravel()
 j=np.tile(e,(1,24)).ravel()
 val=np.tile(element(dx).ravel(),len(e))
 K=coo_matrix((val,(i,j)),shape=(xyz.size,)*2).tocsr()
 K.eliminate_zeros()
 return K
def solve(K,xyz,F,iterative=False,fix=None):
 free=xyz[:,2]>1e-10 if fix is None else ~fix
 dof=np.repeat(free,3)
 A=K[dof,:][:,dof]
 rhs=F[dof]
 U=np.zeros_like(F)
 if iterative=='chol':
  import cvxopt as cvx
  from cvxopt import cholmod
  from scipy.sparse import tril
  lo=tril(A,format='coo')
  Q=cvx.spmatrix(lo.data,lo.row.astype('i'),lo.col.astype('i'),size=A.shape)
  b=cvx.matrix(np.asfortranarray(rhs))
  cholmod.linsolve(Q,b)
  U[dof]=np.asarray(b)
 elif iterative:
  import pyamg
  con=np.tile(np.eye(3),(free.sum(),1))
  r=(xyz[free]-np.average(xyz[free],axis=0))
  rot=np.cross(np.eye(3)[:,None,:],r[None,:,:]).reshape(3,-1).T
  # Three translations and rotations for elasticity.
  block=A.tobsr(blocksize=(3,3))
  ml=pyamg.smoothed_aggregation_solver(block,B=np.column_stack([con,rot]),symmetry='symmetric',strength=('symmetric',{'theta':.03}),smooth=('energy',{'krylov':'cg','maxiter':2}),max_coarse=72)
  M=ml.aspreconditioner(cycle='V')
  for i in range(rhs.shape[1]):
   y,code=cg(A,rhs[:,i],M=M,rtol=2e-9,atol=0,maxiter=400)
   if code:raise RuntimeError('PCG failed '+str(code))
   U[dof,i]=y
 else:
  lu=splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.0)
  U[dof]=lu.solve(rhs)
 C=F.T@U
 rr=K@U-F
 res=np.linalg.norm(rr[dof],axis=0)/np.linalg.norm(rhs,axis=0)
 net=F.copy();net[~dof]+=rr[~dof]
 net=net.reshape(-1,3,F.shape[1]).transpose(0,2,1)
 moment=np.cross(xyz[:,None,:],net).sum(axis=0)
 out=dict(dof=len(dof),relres=res.max(),equilibrium=np.max(abs(net.sum(axis=0))),moment_error=np.max(abs(moment)),reciprocity=np.max(abs(C-C.T))/abs(C).max(),iterative=iterative)
 assert out['relres']<2e-7 and out['equilibrium']<2e-6 and out['moment_error']<2e-6 and out['reciprocity']<1.e-6,out
 C=(C+C.T)*.5
 assert np.linalg.eigvalsh(C).min()>0
 return C,out
def quantities(C,prefix=''):
 out={}
 for mode,i,j in [('paired',0,1),('offset',0,3),('reverse',2,1),('lower',2,3)]:
  a,b,c=C[i,i],C[j,j],C[i,j]
  out[prefix+mode]=1+2*c/(a+b)
  out[prefix+mode+'_rho']=-c/(a*b)**.5
  out[prefix+mode+'_same']=1-2*c/(a+b)
  out[prefix+mode+'_asym']=a/b
 return out
def go(case):
 np.random.seed(20261218)
 stem,n,shift,root,angle=case
 title=f'{stem}_{n}_{shift}_{root}_{angle}';start=time.perf_counter()
 mask,dx,a=profile(stem,n,shift,root,angle)
 elem,xyz,conn=connect(mask,dx)
 F=np.hstack([faces(mask,elem,conn,xyz,dx,w)for w in [.15,.065,.30]])
 K=assemble(conn,xyz,dx)
 iterative=xyz.size>14500
 # Identical loads can be generated by nearby patch widths. Solve only unique ones.
 uniq,idx=np.unique(F.T,axis=0,return_inverse=True)
 C,q=solve(K,xyz,uniq.T,iterative)
 C=C[idx,:][:,idx]
 w=windows().loc[stem]
 row=dict(id=w.id,m3=w.m3,stem=stem,n=n,shift=shift,root=root,angle=angle,nelems=len(conn),nx=mask.shape[0],ny=mask.shape[1],dx=dx[0],dy=dx[1],dz=dx[2],**a,**q)
 for k,label in enumerate(['','narrow_','broad_']):
  m=C[k*4:k*4+4,k*4:k*4+4]
  row.update(quantities(m,label))
  for i in range(4):
   for j in range(i,4):row[label+f'C{i}{j}']=m[i,j]
 print(title,len(conn),xyz.size,round(row['paired'],4),round(time.perf_counter()-start,2),flush=True)
 return row
def run(cases,name):
 store=OUT/'work'/('stages_'+name)
 store.mkdir(exist_ok=True,parents=True)
 import json
 def file(c):return store/('_'.join(map(str,c))+'.json')
 requests=[t for t in cases if not file(t).exists()]
 errors=[]
 if requests:
  with ProcessPoolExecutor(int(os.getenv('TITAN_WORKERS','6'))) as ex:
   jobs={ex.submit(go,c):c for c in requests}
   for fut in as_completed(jobs):
    c=jobs[fut]
    try:q=fut.result()
    except Exception as e:
     errors.append((c,str(e)));print('FAILED',c,e,flush=True);continue
    file(c).write_text(json.dumps(q,indent=2,default=lambda o:o.item()),encoding='utf8')
 if errors:raise RuntimeError(errors)
 a=pd.DataFrame([json.loads(file(c).read_bytes()) for c in cases])
 save(a,name);return a
def main():
 w=windows().query('include==1')
 if '--pilot'in sys.argv:
  cases=[(t,12,0.,0.,0.)for t,r in w.iterrows() if r.id in (1,7,13,17,23)]
  return run(cases,'M3_pilot')
 n=[10,16,22]
 cases=[(t,h,0.,0.,0.)for h in n for t,r in w.iterrows()]
 a=run(cases,'M3_FE')
 print(a.groupby(['n','m3']).paired.median())
if __name__=='__main__':main()


"""Uncondensed P2 tetrahedron check of the H27 face-coupled results.
Element library, load vector assembly, tip geometry and system solution differ.
The angle fields, input section and rigidities are shared model assumptions.
"""
import numpy as np,os,pandas as pd
from scipy.sparse import block_diag,coo_matrix,csc_matrix,diags
from scipy.sparse.linalg import splu
from skfem import MeshTet,Basis,ElementVector,ElementTetP2,FacetBasis,LinearForm,asm
from skfem.models.elasticity import linear_elasticity,lame_parameters
from skfem.helpers import dot
from mechanics import read_basis,AP
from paths import *
import time
@LinearForm
def traction(v,w):return dot(v,w.e)
def build(z,nx,ny,nz,trans=0.):
 ed=ElementVector(ElementTetP2())
 grid=MeshTet.init_tensor(np.linspace(-AP/2,AP/2,nx+1),np.linspace(-.02,.02,ny+1),np.linspace(0,z,nz+1))
 basis=Basis(grid,ed,intorder=3)
 C=asm(linear_elasticity(*lame_parameters(9.8e9,.3)),basis)
 fixed=basis.get_dofs(lambda x:np.isclose(x[2],0.)).all();free=basis.complement_dofs(fixed)
 W=[];positions=[]
 for side in (-1,1):
  # Shift the positive-x face only when trans is nonzero.
  top=1.-(trans if side==1 else 0.)
  faces=grid.facets_satisfying(lambda x:np.isclose(x[0],side*AP/2)&(x[2]>(top-.2)*z)&(x[2]<top*z),boundaries_only=True)
  fb=FacetBasis(grid,ed,facets=faces,intorder=3)
  area=np.sum(fb.dx)
  assert np.isclose(area,z*.2*.040)
  centroid=np.sum(fb.global_coordinates()*fb.dx,axis=(1,2))/area
  positions.append(centroid)
  for axis in [0,2]:
   e=np.zeros((3,)+fb.dx.shape);e[axis,:,:]=1./area
   force=asm(traction,fb,e=e)
   assert abs(np.sum(force)-1.)<1.e-9
   W.append(force[free])
 return C[free][:,free],csc_matrix(np.column_stack(W)),np.stack(positions)
def chain(high=False,level=0,trans=0.):
 b=read_basis();h0=b['h0'][:14];h1=b['h1'][:14];axis=b['nodes'][:14]
 z=np.array([0.,0.,1.]);base=axis+(.34*h0)[:,None]*z
 heights=.51*h0+float(high)*.90*(h1-h0)
 K=[];R=[];end=[];dofs=[]
 t0=time.perf_counter()
 for i,s in enumerate(heights):
  a,bny,dz=[(2,1,.035),(3,2,.024),(4,2,.016)][level]
  nc=5*max(2,int(np.ceil(s/(5*dz))))
  y,w,tips=build(s,a,bny,nc,trans)
  K.append(y);R.append(w);end.append(base[i]+tips);dofs.append(len(y.indptr)-1)
 A=block_diag(K,format='csc')
 W=block_diag(R,format='csc');PTS=np.array(end)
 S=[];G=[];T=[]
 for i in range(13):
  p,q=PTS[i,1],PTS[i+1,0];j=(axis[i]+axis[i+1])/2
  u=q-p;L=np.linalg.norm(u);u=u/L
  T.append(np.dot(u,np.cross([0,1,0],p-j)))
  S.append(540000./L)
  row=np.zeros(4*14);row[4*i+2:4*i+4]=-u[::2];row[4*i+4:4*i+6]=u[::2]
  G.append(row)
 H=diags(S);D=csc_matrix(np.array(G))@W.T
 B=A+D.T@H@D
 # Solve for every post node at once under each unit joint rotation.
 right=-(D.T@H@np.diag(T))
 solver=splu(B.tocsc(),permc_spec='MMD_AT_PLUS_A')
 U=solver.solve(right)
 res=np.max(abs(B@U-right))/np.max(abs(right))
 Y=np.diag(T)+D@U
 k=np.diag(T)@H@Y
 energy=U.T@(A@U)+Y.T@(H@Y)
 err=np.linalg.norm(k-energy)/np.linalg.norm(k)
 assert max(err,res)<2.e-7
 return k,dict(high=bool(high),level=level,offset=trans,free_dofs=B.shape[0],nnz=B.nnz,factors_nnz=solver.nnz,
   energy_rel=err,solve_rel=res,wall_s=time.perf_counter()-t0)
def run():
 v=np.load(DATA/'face_reference.npz')['K']
 refs=pd.read_csv(RES/'face_patterns.csv')
 audit=[];ratios=[]
 A=np.arange(1,14);P=(np.sin(np.pi*np.outer(A,A)/14)/np.sqrt(7))
 for dis in [0.,.2]:
  for lev in [0,1,2]:
   ka=[]
   for h in range(2):
    y,row=chain(h,lev,dis);ka.append(y)
    if dis==0.:row['norm_vs_H27']=np.linalg.norm(y-v[h])/np.linalg.norm(v[h])
    audit.append(row)
    print(lev,dis,h,row['free_dofs'],row['solve_rel'],round(row['wall_s'],2),flush=True)
   g=np.diag(P.T@ka[1]@P)/np.diag(P.T@ka[0]@P)
   b=0 if dis==0 else 4
   near=refs.query("level==1 and caudal_patch==0 and cranial_patch==@b and scheme=='area'").sort_values('pattern').gain.to_numpy()
   compare=abs(g/near-1)
   for j in range(13):ratios.append(dict(level=lev,offset=dis,pattern=j+1,gain_tet10=g[j],gain_H27=near[j],difference_rel=compare[j]))
   print(g[0],g[-1],max(compare))
 csvout(pd.DataFrame(audit),RES/'face_solver_audit.csv')
 csvout(pd.DataFrame(ratios),RES/'face_independent.csv')
if __name__=='__main__':run()
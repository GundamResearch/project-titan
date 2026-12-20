"""Independent tetrahedral check of 3-D bilateral tractions.
scikit-fem integrates each physical facet. Compare work under separate joint
rotations using the primal static condensation of the post displacements.
No H27 routines or calculated contact arms enter this file.
"""
from paths import *
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
from scipy.linalg import block_diag
from skfem import MeshTet,ElementVector,ElementTetP2,Basis,FacetBasis,LinearForm,asm
from skfem.models.elasticity import linear_elasticity,lame_parameters
from skfem.helpers import dot
@LinearForm
def measure(v,w):
 return dot(v,w.unitvec)
def tet_patch(task):
 lev,i,row=task
 nx,ny,dz=[(3,1,.028),(4,2,.019),(5,2,.014)][lev];nz=5*max(2,int(np.ceil(row['h']/(5*dz))))
 a=row['a'];h=row['h'];dy=row['slope']
 y=np.unique(np.r_[0.,np.linspace(.05,.25,ny+1),np.linspace(.25,.75,ny+1),np.linspace(.75,.95,ny+1),1.])*.04-.02
 grid=MeshTet.init_tensor(np.linspace(-a/2,a/2,nx+1),y,np.linspace(0,h,nz+1))
 grid.p[0]+=grid.p[2]*dy
 ed=ElementVector(ElementTetP2())
 basis=Basis(grid,ed,intorder=3);K=asm(linear_elasticity(*lame_parameters(9.8e9,.30)),basis)
 free=basis.complement_dofs(basis.get_dofs(lambda x:np.isclose(x[2],0.)).all())
 # order = caudal negative, caudal positive, cranial negative, cranial positive
 W=[];P=[]
 for face in [-1,1]:
  for side in [-1,1]:
   idx=grid.facets_satisfying(lambda q: (q[2]>.8*h)&(side*q[1]>.010)&(side*q[1]<.018)&(abs(q[0]-q[2]*dy-face*a/2)<1.e-8),boundaries_only=True)
   fb=FacetBasis(grid,ed,facets=idx,intorder=3)
   area=fb.dx.sum()
   assert np.isclose(area,h*.2*.008*np.sqrt(1+dy*dy),rtol=1e-8,atol=1e-15)
   pos=(fb.global_coordinates()*fb.dx).sum((1,2))/area+[row['x'],0.,row['z']]
   P.append(pos)
   for j in range(3):
    e=np.zeros((3,)+fb.dx.shape);e[j]=1./area
    F=asm(measure,fb,unitvec=e)
    assert abs(F.sum()-1.)<1.e-9
    W.append(F[free])
 A=K[free][:,free].tocsc();W=np.array(W).T
 sol=splu(A,permc_spec='MMD_AT_PLUS_A');U=sol.solve(W)
 C=W.T@U
 err=abs(A@U-W).max()
 assert err<1.e-7
 return np.array(P),C,dict(level=lev,route=row['route'],guide=row['guide'],nx=nx,ny=len(y)-1,nz=nz,ndof=len(free),residual=err)
def combined(sub,cp,cross):
 # Local areas are linked through measured patch centroids. Apply a finite
 # rotation separately to each step, with end offset from the hinge.
 P=np.stack([w[0]for w in sub])
 C=block_diag(*[w[1]for w in sub]);D=[];R=[];E=[]
 for i,j in enumerate(cp):
  for side in (0,1):
   sec=1-side if cross else side
   a=P[i,side+2];b=P[i+1,sec];v=b-a;l=np.linalg.norm(v)
   u=v/l;g=np.zeros(120);ind=(i*4+2+side)*3;g[ind:ind+3]=-u
   ind=((i+1)*4+sec)*3;g[ind:ind+3]=u
   D.append(g);E.append(270000./l)
   rr=np.zeros(27)
   for k,v0 in enumerate(np.eye(3)):
    def gap(ep):
     return np.linalg.norm(Rotation.from_rotvec(ep*v0).apply(b-j)+j-a)
    h=1.e-6
    rr[i*3+k]=(gap(h)-gap(-h))/(2*h)
   R.append(rr)
 D=np.array(D);R=np.array(R);E=np.diag(E)
 # Displacement-level equilibrium with 120 interface unknowns
 B=C@D.T@E
 u=np.linalg.solve(np.eye(120)+B@D,-B@R)
 y=D@u+R
 K=R.T@E@y
 assert np.linalg.norm(u+C@D.T@E@y)<1.e-7
 st=1.2e6*np.tile([.45,1.,.55],9)
 m=np.tile([1.,0.,0.],9);theta=np.linalg.solve(K+np.diag(st),m)
 return K,1./(m@theta)
def main():
 df=pd.read_csv(DATA/'outline_jobs.csv').query('case=="outline" and level==1').sort_values(['route','guide'],ascending=[False,True])
 assert df.iloc[0].route=='low' and df.iloc[-1].route=='high'
 m=pd.read_csv(DATA/'mount_route.csv').iloc[1:11]
 joints=np.column_stack([m.x,np.zeros(10),m.z]);joints=.5*(joints[:-1]+joints[1:])
 ref=np.load(DATA/'bilateral_K.npz')['K']
 rm=pd.read_csv(RES/'bilateral_tangent.csv').query('level==1 and layout=="outer" and scheme=="equal_EA" and K_joint==1200000').set_index('mode')
 out=[];solids=[]
 for lev in [0,1,2]:
  jobs=[(lev,i,v)for i,v in enumerate(df.to_dict('records'))]
  with ProcessPoolExecutor(max_workers=min(4,int(os.getenv('TITAN_WORKERS','4'))))as pool:results=list(pool.map(tet_patch,jobs))
  solids.extend([r[2]for r in results])
  for cr,name in enumerate(['parallel','crossed']):
   ratio=[];err=[]
   for h in [0,1]:
    k,a=combined(results[h*10:h*10+10],joints,cr)
    K=ref[cr+1,h]
    err.append(np.linalg.norm(k-K)/np.linalg.norm(K));ratio.append(a)
   v=rm.loc[name];r=ratio[1]/ratio[0]
   entry=dict(level=lev,mode=name,twist_low=ratio[0],twist_high=ratio[1],high_low=r,
      ratio_error=abs(r/v.twist_ratio-1),high_error=abs(ratio[1]/v.twist_high-1),low_error=abs(ratio[0]/v.twist_low-1),max_K_error=max(err))
   out.append(entry);print(entry,flush=True)
 csvout(pd.DataFrame(out),RES/'bilateral_independent.csv');csvout(pd.DataFrame(solids),RES/'bilateral_tet_audit.csv')
if __name__=='__main__':main()
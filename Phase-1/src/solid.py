"""Homogeneous effective solid cantilever benchmarks. 3-D elasticity; no fossil CT implied.
Independent tensor-product H27 assembly and scikit-fem P2 tetrahedra on selected cases.
"""
import numpy as np, pandas as pd,time,os,sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from theory import *
E=EB*RED;NU=.30
def gauss1(q):
 return (np.array([q*(q-1.)*.5,1.-q*q,q*(q+1.)*.5]),np.array([q-.5,-2.*q,q+.5]))
@lru_cache(None)
def shape_data():
 from itertools import product
 v,w=np.polynomial.legendre.leggauss(3)
 def kron(a,b,c):return np.kron(c,np.kron(b,a))
 Q=[];W=[];D=[]
 for k,j,i in product(range(3),repeat=3):
  a,da=gauss1(v[i]);b,db=gauss1(v[j]);c,dc=gauss1(v[k]);Q.append([v[i],v[j],v[k]])
  W.append(w[i]*w[j]*w[k]);D.append([kron(da,b,c),kron(a,db,c),kron(a,b,dc)])
 return np.array(Q),np.array(W),np.array(D)
def h27(L,nx,ny,nz,ratio=1.,ap=AP,width=WW,save_field=False):
 """All dimensions in m, 1 N traction resultant at the free end.
 Map a prismatic parent x0 to x=x0*(1+(ratio-1)*z/L).
 """
 t0=time.perf_counter()
 mu=E/(2*(1+NU));la=E*NU/((1+NU)*(1-2*NU))
 sx=nx*2+1;sy=ny*2+1;sz=nz*2+1;dn=3*sx*sy
 dx=ap/nx;dy=width/ny;dz=L/nz;q,w,D=shape_data()
 idx=np.arange(sx*sy*sz).reshape(sz,sy,sx)
 e0=[idx[2*k:2*k+3,2*j:2*j+3,2*i:2*i+3].ravel()for k in range(nz)for i in range(nx)for j in range(ny)]
 e0=np.array(e0)
 dof=(e0[:,:,None]*3+np.arange(3)).reshape(-1,81)
 # derivative tensor (quadrature, shape index, physical axis).
 templ=[];field=[]
 for k in range(nz):
  z=(k+(q[:,2]+1)/2)*dz;scale=1.+(ratio-1)*z/L
  for i in range(nx):
   if ratio==1. and templ:templ.append(templ[0]);field.append(field[0]);continue
   x0=(i+(q[:,0]+1)/2)*dx-ap/2
   gx=D[:,0,:]*(2./dx)/scale[:,None];gy=D[:,1,:]*(2./dy)
   gz=D[:,2,:]*(2./dz)-gx*(x0*(ratio-1)/L)[:,None]
   gr=np.stack([gx,gy,gz],axis=-1)
   detw=w*(dx*dy*dz/8.)*scale
   M=gr.reshape(27,81)
   A=((M.T*detw)@M).reshape(27,3,27,3)
   C=la*A+mu*A.transpose(0,3,2,1)
   B=mu*np.einsum('iaja->ij',A)
   for a in range(3):C[:,a,:,a]+=B
   templ.append(C.reshape(81,81));field.append(gr)
 ndof=sz*dn
 data=np.repeat(np.array(templ),ny,axis=0).ravel()
 rr=np.repeat(dof,81,axis=1).astype(np.int32).ravel()
 cc=np.tile(dof,(1,81)).astype(np.int32).ravel()
 K=coo_matrix((data,(rr,cc)),shape=(ndof,ndof)).tocsc()
 del data,rr,cc
 def wface(n):
  v=np.ones(2*n+1);v[1::2]=4;v[2:-1:2]=2;return v/v.sum()
 load=np.kron(wface(ny),wface(nx))
 rhs=np.zeros((ndof,3))
 rhs[-dn:]=np.kron(load[:,None],np.eye(3))
 u=np.zeros_like(rhs);u[dn:]=splu(K[dn:,dn:],permc_spec='NATURAL').solve(rhs[dn:])
 r=K@u-rhs;R=r[:dn].reshape(-1,3,3).sum(0)
 C=rhs.T@u;err=np.max(abs(R+np.eye(3)))
 assert max(abs(r[dn:]).max(),err)<1e-6,(L,err)
 assert np.linalg.norm(C-C.T)/np.linalg.norm(C)<1e-7
 out=dict(height_m=L,taper=ratio,nx=nx,ny=ny,nz=nz,dof=ndof,cx=C[0,0],cy=C[1,1],cz=C[2,2],cross=np.max(abs(C-np.diag(np.diag(C)))),resid_N=abs(r[dn:]).max(),reaction_error_N=err,wall_s=time.perf_counter()-t0)
 if save_field:
  # Principal and von Mises stress at 27 Gauss points for the unit AP load.
  cloud=[]
  for e,ue in enumerate(u[dof,0]):
   k=e//(nx*ny);i=e//ny%nx;j=e%ny
   grad=ue.reshape(27,3).T@field[e//ny]
   eps=(grad+grad.transpose(0,2,1))*.5
   sig=la*np.trace(eps,axis1=1,axis2=2)[:,None,None]*np.eye(3)+2*mu*eps
   vm=np.sqrt(1.5*np.sum((sig-np.trace(sig,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3.)**2,axis=(1,2)))
   zg=(k+(q[:,2]+1)/2)*dz
   xg=((i+(q[:,0]+1)/2)*dx-ap/2)*(1.+(ratio-1)*zg/L)
   yg=(j+(q[:,1]+1)/2)*dy-width/2
   cloud.append(np.column_stack([xg,yg,zg,vm,sig[:,2,2]]))
  np.savez_compressed(DATA/f'solid_field_{ratio:.3f}.npz',data=np.vstack(cloud),columns=['x','y','z','vm_Pa_per_N','szz_Pa_per_N'])
 return out
def tetra(L,nx,ny,nz,ratio=1.):
 """Independent discretization, weak-form implementation, and sparse ordering."""
 from skfem import MeshTet,Basis,ElementVector,ElementTetP2,FacetBasis,LinearForm,asm
 from skfem.models.elasticity import linear_elasticity,lame_parameters
 from skfem.helpers import dot
 mesh=MeshTet.init_tensor(np.linspace(-AP/2,AP/2,nx+1),np.linspace(-WW/2,WW/2,ny+1),np.linspace(0,L,nz+1))
 p=mesh.p.copy();p[0]*=1.+(ratio-1.)*p[2]/L
 mesh=MeshTet(p,mesh.t)
 elem=ElementVector(ElementTetP2());basis=Basis(mesh,elem,intorder=3)
 top=mesh.facets_satisfying(lambda x:np.isclose(x[2],L))
 fixed=basis.get_dofs(lambda x:np.isclose(x[2],0)).all()
 free=basis.complement_dofs(fixed)
 fac=FacetBasis(mesh,elem,facets=top)
 K=asm(linear_elasticity(*lame_parameters(E,NU)),basis)
 forces=[]
 for axis in [0,1,2]:
  @LinearForm
  def traction(v,w):return v[axis]/(AP*WW*ratio)
  forces.append(asm(traction,fac))
 F=np.array(forces).T
 assert np.allclose(F.sum(0),1.)
 U=splu(K[free][:,free].tocsc()).solve(F[free]);C=F[free].T@U
 return dict(height_m=L,taper=ratio,nx=nx,ny=ny,nz=nz,dof=basis.N,cx=C[0,0],cy=C[1,1],cz=C[2,2])
def job(args):
 z,ratio,lev=args;nx,ny,h=[(2,1,.04),(3,2,.027),(4,2,.020),(5,3,.016),(6,4,.014)][lev]
 n=max(2,int(np.ceil(z/h)))
 field=(abs(z-.57)<1e-8 and lev==3)
 ans=h27(z,nx,ny,n,ratio,save_field=field)
 A=AP*WW;Gm=E/(2*(1+NU));I=WW*AP**3/12.
 ans.update(level=lev,cb=z**3/(3*E*I),ct=z**3/(3*E*I)+z/(5/6*Gm*A),cz_bar=z/(E*A))
 return ans
def main():
 b=read_basis();z=np.r_[.51*b['h0'],.51*b['h0']+.9*(b['h1']-b['h0'])]
 heights=sorted(set(np.round(np.r_[z,np.arange(.04,.741,.025),[.065,.15,.32,.57,.74]],9)))
 tasks=[(h,rat,2)for rat in [1.,98/76]for h in heights]
 tasks.extend([(h,rat,level)for level in [0,1,3,4]for rat in [1.,98/76]for h in [.065,.15,.32,.57]])
 t0=time.perf_counter();records=[]
 with ProcessPoolExecutor(10)as pool:
  for i,row in enumerate(pool.map(job,tasks)):
   records.append(row)
   if (i+1)%50==0:print('H27',i+1,len(tasks),round(time.perf_counter()-t0,2),flush=True)
 df=pd.DataFrame(records)
 csvout(df,RES/'solid_h27.csv')
 t=[]
 for h in [.15,.57]:
  for rat in [1.,98/76]:
   a=tetra(h,4,2,int(np.ceil(h/.020)),rat);tmp=df[(df.level==4)&(df.height_m==h)&(df.taper==rat)].iloc[0]
   for key in ['cx','cy','cz']:a[key+'_rel_to_H27fine']=a[key]/tmp[key]-1.
   t.append(a);print('tetra',h,rat,a['cx_rel_to_H27fine'],flush=True)
 csvout(pd.DataFrame(t),RES/'solid_tet10.csv')
 print('done',time.perf_counter()-t0)
if __name__=='__main__':main()
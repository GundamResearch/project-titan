"""TITAN I mount geometry, normalized patch work and quadratic brick solver.
Standalone extraction for independent reassembly of the test system.
x increases cranially, z upwards. metres, newtons, radians.
"""
import os,sys
from functools import lru_cache
from dataclasses import dataclass,replace
import numpy as np,pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import block_diag
from sections import R,OUT,save,write,O
E=14e9*.7
NU=.30
D=R/'data/source'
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
def weights(n,pair):
 """Integrated quadratic shape functions over an arbitrary sub-interval."""
 a,b=pair;u=np.zeros(2*n+1)
 def W(q):return np.array([q**3/6.-q*q/4.,q-q**3/3.,q**3/6.+q*q/4.])
 for j in range(n):
  lo=max(-1.,2*(n*a-j)-1);hi=min(1.,2*(n*b-j)-1)
  if lo<hi:u[2*j:2*j+3]+=(W(hi)-W(lo))/(2*n*(b-a))
 assert np.isclose(np.sum(u),1.) and np.isclose(np.linspace(0,1,2*n+1)@u,(a+b)/2.)
 return u
@dataclass(frozen=True)
class Bar:
 x:float
 z:float
 h:float
 a:float
 w:float
 slope:float
 def at(self,t,side=0):
  # side = -1 caudal, +1 cranial
  return np.array([self.x+self.slope*t*self.h+side*self.a/2,self.z+t*self.h])
 def short(self,frac=.40):
  return replace(self,h=self.h*frac)
def checks(posts,v):
 out=[]
 for i,(a,b)in enumerate(zip(posts,posts[1:])):
  zs=[max(a.z,b.z),min(a.z+a.h,b.z+b.h)]
  sep=min((b.at((z-b.z)/b.h,-1)-a.at((z-a.z)/a.h,+1))[0] for z in zs) if zs[1]>=zs[0] else np.inf
  p=a.at(.9,1);q=b.at(.9,-1);t=q-p;u=t/np.linalg.norm(t)
  J=(v[i]+v[i+1])/2;r=(q[1]-J[1])*u[0]-(q[0]-J[0])*u[1]
  good=min(sep,t[0]-a.slope*t[1],t[0]-b.slope*t[1],r)>0
  out.append(dict(gap=i+1,minimum_spacing_m=sep,exit_component_a_m=t[0]-a.slope*t[1],exit_component_b_m=t[0]-b.slope*t[1],
    joint_x_m=J[0],joint_z_m=J[1],dx_m=t[0],dz_m=t[1],angle_deg=np.degrees(np.arctan2(t[1],t[0])),length_m=np.linalg.norm(t),arm_m=r,valid=bool(good)))
 return pd.DataFrame(out)
def evaluate_bar(bar,level,nstrip,bands=None,layers_override=None):
 """Quadratic isoparametric mesh of a slanted solid with an affine Jacobian.
 Use the inverse transpose of the full Jacobian, without a beam rotation.
 Strip weights measure work on the actual inclined area. The constant
 inclined surface metric cancels in each normalized uniform traction.
 """
 nx,ny,dz,m=[(3,2,.025,6),(5,3,.015,10),(6,4,.012,13)][level];nz=max(m,int(np.ceil(bar.h/dz)))
 if layers_override is not None:nz=int(layers_override)
 J=np.diag([bar.a/nx,bar.w/ny,bar.h/nz])/2
 J[0,2]=bar.slope*J[2,2]
 _,w,D=shape_data()
 A=(np.linalg.inv(J).T @ D).transpose(0,2,1).reshape(27,81)
 T=(A.T*(w*np.linalg.det(J)))@A;T=T.reshape(27,3,27,3)
 mu=E/(2*(1+NU));la=2*mu*NU/(1-2*NU)
 B=la*T+mu*T.transpose(0,3,2,1)
 for i in range(3):B[:,i,:,i]+=mu*np.einsum('iaja->ij',T)
 idx=np.arange((2*nz+1)*(2*ny+1)*(2*nx+1)).reshape(2*nz+1,2*ny+1,2*nx+1)
 conn=idx[:-1:2,:-1:2,:-1:2].reshape(-1,1)+idx[:3,:3,:3].ravel()
 dof=(3*conn[:,:,None]+np.arange(3)).reshape(-1,81).astype('int32')
 off=idx[0].size*3;sz=idx.size*3
 K=coo_matrix((np.tile(B.ravel(),len(dof)),(np.repeat(dof,81,axis=1).ravel(),np.tile(dof,(1,81)).ravel())),shape=(sz,sz)).tocsc()
 wy=weights(ny,(0.,1.))
 block=np.zeros((idx.size,3,4*nstrip))
 for j in range(nstrip):
  wz=weights(nz,(.8+j*.2/nstrip,.8+(j+1)*.2/nstrip)if bands is None else bands[j])
  for k,x in enumerate([0,-1]):
   for h,i in enumerate([0,2]):block[idx[:,:,x],i,4*j+2*k+h]=np.outer(wz,wy)
 F=block.reshape(sz,-1)
 U=np.zeros_like(F)
 U[off:]=splu(K[off:,off:],permc_spec='NATURAL').solve(F[off:])
 C=F.T@U;r=K@U-F;err=abs(r[off:]).max()
 # Check reaction forces and moments in the displaced coordinate grid.
 xyz=np.stack(np.unravel_index(idx.ravel(),idx.shape),axis=1)[:,::-1]@J.T
 residual=F.copy();residual[:off]+=r[:off]
 t=residual.reshape(-1,3,len(C)).transpose(0,2,1)
 ferr=abs(t.sum(0)).max();merr=abs(np.cross(xyz[:,None,:],t).sum(0)).max()
 rec=abs(C-C.T).max()/abs(C).max()
 assert abs(err)<1e-6 and ferr<2e-6 and merr<1e-6 and rec<2e-7
 return (C+C.T)/2,dict(height_m=bar.h,AP_m=bar.a,width_m=bar.w,slope=bar.slope,level=level,nx=nx,ny=ny,nz=nz,ndof=sz,strips=nstrip,
   node_N=err,force_error_N=ferr,moment_error_Nm=merr,reciprocity=rec)

def mounting():
 s=pd.read_csv(D/'mount_sections.csv')
 v=pd.read_csv(D/'mount_route.csv').iloc[:11]
 f=pd.read_csv(D/'fossil_measurements.csv')
 fem=f.set_index('specimen').femur_mm
 ap=(f.AP_base_mm.dropna().iloc[0]/1000)*fem['NCSM_14345']/fem['OMNH_10146']
 t=v.iloc[0]
 first=Bar(t.x,t.z_arch_proxy,.9*(t.z_tip-t.z_arch_proxy),ap,.040,0.)
 bars=[first]+[Bar(r.root_x_m,r.root_z_m,r.free_m,r.width_m,.040,r.dx_dz)for r in s.itertuples()]
 xy=v[['x','z']].to_numpy()
 with np.load(D/'mount_basis.npz',allow_pickle=False)as m:
  w=9.80665*(m['dist'][0,:10,1,0]-m['joints'][:10,0]*m['dist'][0,:10,0,0])
  assert np.allclose(m['joints'][:10][:,[0,2]],(xy[1:]+xy[:-1])/2)
 assert len(bars)==11
 return bars,xy,w
def jobs():
 bars,xy,w=mounting()
 for level in [1,0,2]:
  for route in ['short','high']:
   ps=bars if route=='high' else [a.short()for a in bars]
   for i,b in enumerate(ps):yield level,route,i,b
def build(task):
 l,r,i,b=task
 C,q=evaluate_bar(b,l,1)
 return C,dict(route=r,guide=i,**q)
def main():
 from concurrent.futures import ProcessPoolExecutor
 out={}
 rows=[]
 with ProcessPoolExecutor(int(os.getenv('TITAN_WORKERS','5')))as pool:
  for c,row in pool.map(build,jobs()):
   rows.append(row);out[f"{row['level']}_{row['route']}_{row['guide']}"]=c
 np.savez_compressed(O/'post_response.npz',**out)
 save(pd.DataFrame(rows),'post_balance')
 bars,xy,w=mounting()
 s=pd.DataFrame({'guide':range(11),'root_x':[x.x for x in bars],'root_z':[x.z for x in bars],'pitch_slope':[x.slope for x in bars],'free':[x.h for x in bars],'a':[x.a for x in bars],'b':[x.w for x in bars],'reference_x':xy[:,0],'reference_z':xy[:,1],'moment_next_Nm':np.r_[w,np.nan]})
 save(s,'post_geometry')
 print(len(rows),'H27 responses. Max residual',max(x['node_N']for x in rows))
def problem(route='high',level=1,include=False):
 bars,v,w=mounting()
 if route=='short':bars=[x.short()for x in bars]
 with np.load(O/'post_response.npz')as d:cs=[d[f'{level}_{route}_{i}']for i in range(len(bars))]
 i=0 if include else 1
 return bars[i:],cs[i:],v[i:],w[i:]
if __name__=='__main__':main()

"""Recover full displacement fields from applied patch tractions.
A second quadratic brick implementation uses explicit engineering strains B and
a Voigt constitutive matrix. It shares the geometry and preload solution with R.
Pass --model to write model geometry only to the requested model library.
"""
from restlength import Series
from paths import *
import math,sys,os,numpy as np,pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

STATES=np.arange(7)*.005

def grid(bar):
 nx,ny,nz=5,3,max(10,math.ceil(bar.h/.015))
 shape=(2*nz+1,2*ny+1,2*nx+1)
 idx=np.arange(np.prod(shape)).reshape(shape)
 z,y,x=(g.ravel()/(k-1)for g,k in zip(np.indices(shape),shape))
 coords=np.c_[bar.x+bar.a*(x-.5)+bar.slope*bar.h*z,bar.w*(y-.5),bar.z+bar.h*z]
 conn=np.array([idx[k:k+3,j:j+3,i:i+3].ravel() for k in range(0,2*nz,2) for j in range(0,2*ny,2)for i in range(0,2*nx,2)])
 return idx,coords,conn

def basis(t):
 return np.array([(2*t-1)*(t-1),4*t*(1-t),t*(2*t-1)]),np.array([4*t-3,4-8*t,4*t-1])

def element(c):
 nu=.30;E=9.8e9
 # Stress components are xx yy zz xy yz zx. The last three strains use engineering shear.
 mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
 D=np.diag([mu*2]*3+[mu]*3);D[:3,:3]+=lam
 a,w=np.polynomial.legendre.leggauss(3);a=.5+.5*a;w=w/2
 K=np.zeros((81,81));V=0
 for i,j,k in np.ndindex(3,3,3):
  x,dx=basis(a[i]);y,dy=basis(a[j]);z,dz=basis(a[k])
  b=lambda x,y,z:np.einsum('i,j,k->kji',x,y,z).ravel()
  G=np.c_[b(dx,y,z),b(x,dy,z),b(x,y,dz)]
  J=c.T@G;det=np.linalg.det(J)
  assert det>0
  H=G@np.linalg.inv(J)
  B=np.zeros((6,len(c)*3))
  for l in range(3):
   B[l,l::3]=H[:,l];m=(l+1)%3
   B[3+l,l::3]=H[:,m];B[3+l,m::3]=H[:,l]
  dv=det*w[i]*w[j]*w[k]
  V+=dv;K+=(B.T@D@B)*dv
 return K,V

def face_weights(n,a=0.,b=1.):
 # Integrate exact quadratic polynomials on each subinterval of the face.
 def prim(t):return np.array([(2/3*t-1.5)*t*t+t,2*t*t-(4/3)*t**3,2/3*t**3-.5*t*t])
 out=np.zeros(2*n+1)
 for i in range(n):
  t0=max(a*n-i,0.);t1=min(b*n-i,1.)
  if t1>t0:out[2*i:2*i+3]+=(prim(t1)-prim(t0))/(n*(b-a))
 assert abs(out.sum()-1)<2e-13
 return out

def shell(idx):
 q=[]
 for g,rev in [(idx[0],1),(idx[-1],0),(idx[:,0],0),(idx[:,-1],1),(idx[:,:,0],1),(idx[:,:,-1],0)]:
  f=np.stack([g[:-1,:-1],g[:-1,1:],g[1:,1:],g[1:,:-1]],-1).reshape(-1,4)
  q.append(f[:,::-1] if rev else f)
 members,faces=np.unique(np.vstack(q),return_inverse=True)
 return members,faces.reshape(-1,4)

def field(bar,loads):
 idx,X,conn=grid(bar)
 K0,dV=element(X[conn[0]])
 dof=(conn[:,:,None]*3+np.arange(3)).reshape(len(conn),-1)
 n=X.size
 K=coo_matrix((np.tile(K0.ravel(),len(conn)),(np.repeat(dof,81,axis=1).ravel(),np.tile(dof,(1,81)).ravel())),(n,n)).tocsc()
 nn=idx[0].size*3
 assert abs(dV*len(conn)-bar.a*bar.w*bar.h)<1e-11
 F=np.zeros((n,4))
 W=np.outer(face_weights((idx.shape[0]-1)//2,.80,1.),face_weights((idx.shape[1]-1)//2))
 for j,k in enumerate([0,-1]):
  F[idx[:,:,k]*3,2*j]=W
  F[idx[:,:,k]*3+2,2*j+1]=W
 b=F@loads.T
 x=np.zeros_like(b)
 x[nn:]=splu(K[nn:,nn:],permc_spec='NATURAL').solve(b[nn:])
 U=x.T.reshape(len(loads),-1,3)
 err=K@x-b
 reactions=b.copy();reactions[:nn]+=err[:nn]
 raw=reactions.T.reshape(len(loads),-1,3)
 free=np.max(abs(err[nn:]),axis=0)
 fr=np.linalg.norm(raw.sum(1),axis=1)
 mr=np.linalg.norm(np.cross(X-X[:nn//3].mean(0),raw).sum(1),axis=1)
 gx,faces=shell(idx)
 def vol(x):
  a,b,c,d=x[faces].transpose(1,0,2)
  return ((np.cross(b,c)+np.cross(c,d))*a).sum()/6.
 assert np.isclose(vol(X[gx]),bar.a*bar.w*bar.h)
 v=np.array([vol((X+t)[gx])for t in U])
 norm=np.linalg.norm(U,axis=2)
 energy=.5*np.sum((K@x)*x,axis=0)
 p=(x.T@F)
 return dict(shape=np.array(idx.shape),X=X,U=U,shell=gx,faces=faces,force=loads,patch=p,
     volume=v,max_mm=norm.max(1)*1e3,free_error_N=free,force_error_N=fr,moment_error_Nm=mr,energy_J=energy)

def main():
 create='--model' in sys.argv
 if create:
  m=Path(os.environ['TITAN_3D'])/'Source'
  assert m.is_dir()
 ds={};rows=[];links=[];totals=[]
 evidence=pd.read_csv(RES/'restlength_gaps.csv').query('name=="extended" and rule=="area" and multiplier==1 and pre==.03')
 for high,route in enumerate(['low','high']):
  s=Series('extended',bool(high))
  states=[s.solve(np.full(10,540000.),(1.-p)*s.L)for p in STATES]
  ref=evidence[evidence.route==route]
  assert max(abs(states[-1]['T']-ref.tension_N))<1.e-5
  expected=np.array([np.r_[0.,0.,q['u'],0.,0.]for q in states]).reshape(len(STATES),11,4)
  load=np.zeros_like(expected);anchors=[]
  for j,(p,q) in enumerate(zip(STATES,states)):
   act=q['current']*(q['T']/q['l'])[:,None]
   load[j,:-1,2:]=act;load[j,1:,:2]=-act
   a=s.a+s.j+expected[j,:-1,2:]
   b=s.b+s.j+expected[j,1:,:2]
   anchors.append(np.stack([a,b],1))
   assert np.max(abs((b-a)-q['current']))<1.e-12
   for k,(l,t,v) in enumerate(zip(q['l'],q['T'],q['M'])):
    links.append(dict(route=route,pre=p,gap=k+1,free_m=s.L[k]*(1-p),length_m=l,tension_N=t,support_Nm=v,
       gravity_Nm=ref.target_Nm.iloc[k],share=v/ref.target_Nm.iloc[k]))
  ds[route+'_anchors']=np.array(anchors)
  ds[route+'_tension']=np.array([q['T']for q in states])
  energy=np.zeros(len(STATES))
  for i,bar in enumerate(s.bs):
   d=field(bar,load[:,i])
   energy+=d['energy_J']
   for key in ['shape','X','U','shell','faces','force','patch']:
    ds[route+f'_{i:02d}_'+key]=d[key]
   check=abs(d['patch']-expected[:,i])
   if i==0:check[:,:2]=0.
   if i==10:check[:,2:]=0.
   for j,p in enumerate(STATES):
    rows.append(dict(route=route,pre=p,support=i,nodes=len(d['X']),elements=int(np.prod((d['shape']-1)//2)),
      volume_m3=d['volume'][j],max_mm=d['max_mm'][j],free_residual_N=d['free_error_N'][j],
      force_residual_N=d['force_error_N'][j],moment_residual_Nm=d['moment_error_Nm'][j],
      patch_error_m=max(check[j]),solid_energy_J=d['energy_J'][j]))
  for j,(p,q)in enumerate(zip(STATES,states)):
   soft=.5*q['T']@(q['l']-(1.-p)*s.L)
   totals.append(dict(route=route,pre=p,solid_J=energy[j],tensile_J=soft,
     total_J=q['energy'],error_J=abs(energy[j]+soft-q['energy']),caudal_share=q['M'][0]/ref.target_Nm.iloc[0]))
 if create:
  np.savez_compressed(m/'Flexure.npz',pre=STATES,**ds)
  save_json(m/'Flexure.json',dict(states=STATES,SI=True,compression='floating point DEFLATE lossless',
    coordinates='x cranial, y left, z dorsal, in metres. Each bar is positioned before display offsets.',
    shape='z,y,x nodal grid in C order. Every 2x2x2 block of intervals defines one quadratic H27.',
    X='nodal reference positions',U='state x node x xyz displacement',shell='exterior node indices',
    faces='counterclockwise quad cycles indexing shell',force='applied patch N in caudal x,z and cranial x,z order',
    patch='traction-weighted displacement m in the same order',anchors='state x gap x end x (x,z), in metres',
    tension='state x gap, N',sha256=digest(m/'Flexure.npz')))
 d=pd.DataFrame(rows);e=pd.DataFrame(totals)
 print(d.groupby('route')[['max_mm','patch_error_m','force_residual_N','moment_residual_Nm']].max())
 print(e.query('pre==.03'))
 assert d.patch_error_m.max()<1.e-8 and d.force_residual_N.max()<1.e-4 and d.moment_residual_Nm.max()<1.e-4
 assert e.error_J.max()<1.e-6 and d.volume_m3.min()>0
 csvout(d,RES/'field_displacements.csv')
 csvout(e,RES/'field_energy.csv')
 csvout(pd.DataFrame(links),RES/'field_links.csv')
if __name__=='__main__':main()
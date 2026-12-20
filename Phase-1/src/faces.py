"""Two distinct entheses on each post. Project their complete 4 x 4 compliance
per post (AP and vertical on each side), including inter-face cross terms.
A second solver joins a chain of uncondensed tetrahedral meshes directly.
"""
from network import *
from solid import shape_data
from scipy.sparse.linalg import splu
from scipy.sparse import coo_matrix,csc_matrix,block_diag as spdiag,diags
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
E=9.8e9;NU=.30
patches=[(.8,1.),(.6,1.),(.4,1.),(.9,1.),(.6,.8),(.4,.6),(.2,.4),(.0,1.)]
conditions=[(0,0),(1,1),(2,2),(3,3),(4,4),(5,5),(6,6),(7,7),(0,4),(4,0),(0,5),(5,0)]
def lock():
 p=ROOT/'history/freeze_v5/LOCK.json'
 assert digest(p)=='0e57320ed74a065870d8b794d8d6f33ce76d5302635658c8579655b17d2f967c'
 for k,v in read_json(p)['files'].items():assert digest(p.parent/k)==v
def weights(n,pair):
 """Integrated quadratic shape functions over an arbitrary sub-interval."""
 a,b=pair;u=np.zeros(2*n+1)
 def W(q):return np.array([q**3/6.-q*q/4.,q-q**3/3.,q**3/6.+q*q/4.])
 for j in range(n):
  lo=max(-1.,2*(n*a-j)-1);hi=min(1.,2*(n*b-j)-1)
  if lo<hi:u[2*j:2*j+3]+=(W(hi)-W(lo))/(2*n*(b-a))
 assert np.isclose(np.sum(u),1.) and np.isclose(np.linspace(0,1,2*n+1)@u,(a+b)/2.)
 return u
def block_rect(h,nx,ny,nz):
 """Independent engineering-strain assembly with the same H27 shape functions."""
 q,w,D=shape_data();d=np.array([AP/nx,WW/ny,h/nz])
 gradient=D.transpose(0,2,1)*(2/d)[None,None,:]
 # engineering strain vector (xx, yy, zz, xy, yz, xz)
 B=np.zeros((27,6,81))
 for k in range(3):B[:,k,k::3]=gradient[:,:,k]
 for k,(i,j) in enumerate([(0,1),(1,2),(0,2)],3):
  B[:,k,i::3]=gradient[:,:,j];B[:,k,j::3]=gradient[:,:,i]
 mu=E/(2*(1+NU));la=E*NU/(1+NU)/(1-2*NU)
 C=np.diag([2*mu]*3+[mu]*3)
 C[:3,:3]+=la
 U=B.reshape(-1,81)
 Ke=U.T@((C@B)*(w[:,None,None]*np.prod(d)/8)).reshape(-1,81)
 Ke=(Ke+Ke.T)/2
 ax=[np.linspace(-AP/2,AP/2,2*nx+1),np.linspace(-WW/2,WW/2,2*ny+1),np.linspace(0,h,2*nz+1)]
 xyz=np.array(np.meshgrid(*ax[::-1],indexing='ij'))[::-1].reshape(3,-1).T
 idx=np.arange(len(xyz)).reshape(2*nz+1,2*ny+1,2*nx+1)
 nodes=idx[:-1:2,:-1:2,:-1:2].reshape(-1,1)+idx[:3,:3,:3].ravel()
 ix=(nodes[:,:,None]*3+np.arange(3)).reshape(-1,81).astype('int32')
 K=coo_matrix((np.tile(Ke.ravel(),len(nodes)),(np.repeat(ix,81,axis=1).ravel(),np.tile(ix,(1,81)).ravel())),shape=(3*len(xyz),)*2).tocsc()
 W=np.zeros((len(xyz),3,len(patches)*4))
 wy=weights(ny,(0.,1.))
 for i,v in enumerate(patches):
  wz=weights(nz,v)
  patch=np.outer(wz,wy)
  for side,x in enumerate([0,-1]):
   for j,comp in enumerate([0,2]):
    W[idx[:,:,x],comp,i*4+side*2+j]=patch
 return K,W.reshape(len(xyz)*3,-1),xyz,3*idx[0].size
def response(height,nx,ny,nz):
 K,F,xyz,off=block_rect(height,nx,ny,nz)
 U=np.zeros_like(F);U[off:]=splu(K[off:,off:],permc_spec='NATURAL').solve(F[off:])
 y=K@U-F;delta=abs(y[off:]).max()
 y[off:]=0.;y+=F
 f=y.reshape(len(xyz),3,-1)
 moment=np.cross(xyz[:,None,:],f.transpose(0,2,1)).sum(axis=0)
 force_err=abs(f.sum(0)).max();mom_err=abs(moment).max()
 C=F.T@U
 asym=abs(C-C.T).max()/abs(C).max()
 assert max(force_err,mom_err,delta)<3.e-6 and asym<2.e-7
 # Covariance table over different heights, sides and directions.
 return (C+C.T)/2,dict(nx=nx,ny=ny,nz=nz,dofs=K.shape[0],node_N=delta,force_error_N=force_err,moment_error_Nm=mom_err,asym=asym)
def do_solids(job):
 ix,h,level=job
 nx,ny,dz,minimum=[(3,2,.028,6),(5,3,.015,10),(6,4,.012,13)][level]
 z,meta=response(h,nx,ny,max(minimum,int(np.ceil(h/dz))))
 return z,dict(**meta,guide=ix%14,high=bool(ix//14),height=h,level=level)
def inputs():
 b=read_basis();d=np.r_[net(b,False,'prism')['d'],net(b,True,'prism')['d']]
 jobs=[(i,h,level)for level in (0,1,2)for i,h in enumerate(d)]
 with ProcessPoolExecutor(max_workers=min(7,int(os.getenv('TITAN_WORKERS','7'))))as pool:
  out=[]
  for j,w in enumerate(pool.map(do_solids,jobs)):
   out.append(w)
   if (j+1)%14==0:print('paired-face H27',j+1,'/',len(jobs),flush=True)
 csvout(pd.DataFrame([m for z,m in out]),RES/'face_solid_audit.csv')
 C=np.stack([z for z,m in out]).reshape(3,2,14,4*len(patches),-1)
 np.savez_compressed(DATA/'face_matrices.npz',C=C,patches=patches)
 return C
def path_data(b,high,patch_pair):
 left,right=patch_pair;n=b['nd']
 g=net(b,high,'prism');d=g['d']
 def points(which,sign):
  return g['roots']+np.column_stack((np.full(n+1,sign*AP/2),np.zeros(n+1),d*np.mean(patches[which])))
 L=points(left,-1);R=points(right,+1)
 a=R[:-1];z=L[1:]
 dl=z-a;l=np.linalg.norm(dl,axis=1);u=dl/l[:,None]
 arm=np.cross(z-b['joints'][:n],u)[:,1]
 assert np.min(arm)>0 and np.min(dl[:,0])>0
 # Jacobian maps local variables [caudal x,z, cranial x,z] into gap extension
 D=np.zeros((n,n+1,4));ix=np.arange(n)
 D[ix,ix,2:]=-u[:,::2];D[ix,ix+1,:2]=u[:,::2]
 cap=WW*np.minimum(d[:-1]*np.diff(patches[right])[0],d[1:]*np.diff(patches[left])[0])
 return dict(L=l,u=u,arm=arm,D=D.reshape(n,-1),footprint=cap,lo=L,hi=R,d=d)
def select(C,pair):
 i,j=pair;q=[i*4,i*4+1,j*4+2,j*4+3]
 return C[:,q][:,:,q]
def op(g,C,ea,shared=True):
 d=g['D']
 block=spdiag([csc_matrix(m) for m in C],format='csr')
 flex=(d@block)@d.T
 S=np.diag(g['L']/ea)+(flex if shared else np.diag(flex.diagonal()))
 R=np.diag(g['arm']);K=R.T@np.linalg.solve(S,R)
 return K,S,flex
def means(x):
 return dict(min=float(np.min(x)),mean=float(np.mean(x)),max=float(np.max(x)))
def basic(C,levels):
 b=read_basis()
 first=[];mode=[];maps=[];forces=[];ks=[]
 for pair in conditions:
  a,c=[path_data(b,i,pair)for i in (False,True)]
  i,j=pair
  m0=dict(caudal_patch=i,cranial_patch=j,caudal_height=np.mean(patches[i]),cranial_height=np.mean(patches[j]),
    caudal_coverage=np.diff(patches[i])[0],cranial_coverage=np.diff(patches[j])[0])
  for level in levels:
   mats=[select(C[level,h],pair)for h in (0,1)]
   # Bound the area by the smaller footprint, as one alternative, not a biological law.
   low_bound=min(a['footprint'].min(),c['footprint'].min())
   schemes={'area':(540e3,540e3),'volume':(540e3,540e3*a['L'].sum()/c['L'].sum()),
     'common_min':(low_bound*120e6,)*2,'local_limit':tuple(120e6*np.minimum(gg['footprint'],.0045) for gg in (a,c)),
     'stiffer':(1800.e3,1800.e3),'softer':(120.e3,120.e3)}
   for label,ea in schemes.items():
    m1=m0|dict(level=level,scheme=label)
    systems=[]
    for h,g in enumerate((a,c)):
     K,S,flex=op(g,mats[h],ea[h]);systems.append(K)
     if level==1 and label=='area':
      coupling=-np.diag(flex,1)/np.sqrt(np.diag(flex)[:-1]*np.diag(flex)[1:])
      for t in range(13):
       maps.append(m1|dict(high=h,link=t,arm_m=g['arm'][t],length_m=g['L'][t],
         face_area_mm2=1e6*g['footprint'][t],area_demand_ratio=.0045/g['footprint'][t],elastic_self_m_N=flex[t,t],
         next_coupling=coupling[t] if t<12 else np.nan))
     values=energies(K)
     if level==1 and pair==(0,0)and label=='area':ks.append(K)
    l,r=map(energies,systems);rt=r/l
    first.append(dict(**m1,first=rt[0],last=rt[-1],crossing=int((np.where(rt<1)[0]+1).min())if np.any(rt<1)else np.nan,
        min_area_mm2=low_bound*1e6,min_EA_low_kN=np.min(ea[0])/1000,min_EA_high_kN=np.min(ea[1])/1000,
        volume_low_L=np.sum(ea[0]*a['L'])/120e3,volume_high_L=np.sum(ea[1]*c['L'])/120e3))
    for idx,v in enumerate(rt):mode.append(dict(**m1,pattern=idx+1,k_low=l[idx],k_high=r[idx],gain=v))
    if level==1:
     from budget import loads
     forces.extend([m1|rr for rr in loads(b,*systems)])
 t=pd.DataFrame(first)
 for zz,nm in [(mode,'face_patterns'),(first,'face_sensitivity'),(maps,'face_links'),(forces,'face_loads')]:csvout(pd.DataFrame(zz),RES/(nm+'.csv'))
 np.savez_compressed(DATA/'face_reference.npz',K=np.stack(ks))
 x=t.query('caudal_patch==0 and cranial_patch==0 and scheme=="area"').sort_values('level')
 print(x[['level','first','last','crossing','min_area_mm2','volume_low_L','volume_high_L']].round(6).to_string(index=False))
 score=x.query('level==1').iloc[0]
 save_json(RES/'face_forecast.json',dict(P1=bool(score['first']>1),P2=bool(score['last']<1),P3=bool(score['first']<3.74038774),
    case='Patches 0 and 0 at level 1, fixed area',first=score['first'],last=score['last']))
 print(t.query('level==1 and scheme=="area"')[['caudal_patch','cranial_patch','first','last']].round(4).to_string(index=False))
if __name__=='__main__':
 import sys
 lock()
 basic(np.load(DATA/'face_matrices.npz')['C'] if '--reuse'in sys.argv else inputs(),[0,1,2])
"""Y. Moving the unilateral stop from rigid bodies to compliant post faces.
Independent curved-H27 assembly here, controlled pressure patches, N m / m.
"""
from pathlib import Path
from itertools import product
from functools import lru_cache
import sys,os,json
import numpy as np,pandas as pd
from scipy.linalg import block_diag
from scipy.sparse.linalg import splu
from quadratic import quadratic
from prism import weights,mounting,E,NU
from transfer import INF,EA
from engagement import run as baseline,M0
from sweep import raw,GEOS
from tilt import fitted
from sections import R,O,OUT,save,write
scale=.02
def cell(a,b):
 return (.5*(a+b),b-a)
def cut(z,d=.10):return (z-d/2,z+d/2)
def pairs(b,c):
 for q in [.1,.25,.5,.7,.8,.9,.95]:
  t=(.8,1.)if q==.9 else cut(q)
  yield f'fraction{int(q*100)}',t,t
 lo=max(b.z,c.z);hi=min(b.z+b.h,c.z+c.h)
 assert hi>lo
 for q in [.1,.5,.9]:
  z=lo+q*(hi-lo)
  yield f'level{int(q*100)}',cut((z-b.z)/b.h,.1*(hi-lo)/b.h),cut((z-c.z)/c.h,.1*(hi-lo)/c.h)
def probe(b,level,side,bands):
 nx,ny,dz,nm=[(3,2,.025,6),(5,3,.015,10),(6,4,.012,13)][level]
 nz=max(nm,int(np.ceil(b.h/dz)))
 grid=np.arange((2*nz+1)*(2*nx+1)*(2*ny+1)).reshape(2*nz+1,2*ny+1,2*nx+1)
 s=np.stack(np.unravel_index(grid.ravel(),grid.shape),axis=1)[:,::-1]/np.array([2*nx,2*ny,2*nz])
 xyz=s*np.array([b.a,b.w,b.h]);xyz[:,0]+=b.slope*xyz[:,2]
 idx=grid[:-1:2,:-1:2,:-1:2].reshape(-1,1)+grid[:3,:3,:3].ravel()
 K,info=quadratic(xyz,idx,NU)
 assert abs(info['volume_m3']/(b.h*b.a*b.w)-1)<1.e-8
 nf=4+len(bands)*2
 F=np.zeros((len(xyz),3,nf))
 for j,(face,bounds)in enumerate([(0,(.8,1.)),(-1,(.8,1.))]+[(side,v)for v in bands]):
  panel=grid[:,:,face];w=np.outer(weights(nz,bounds),weights(ny,(0.,1.)))
  for u,l in enumerate([0,2]):F[panel,l,2*j+u]=w
  assert np.isclose(w.sum(),1.) and np.isclose(np.sum(w*xyz[panel,2]),np.mean(bounds)*b.h)
 F=F.reshape(-1,nf)
 nz0=grid[0].size*3
 U=np.zeros_like(F);U[nz0:]=splu(K[nz0:,nz0:].tocsc(),permc_spec='NATURAL').solve(F[nz0:])
 err=K@U-F
 C=F.T@U/E
 res=abs(err[nz0:]).max()
 rec=abs(C-C.T).max()/abs(C).max()
 load=F.copy();load[:nz0]+=err[:nz0]
 t=load.reshape(len(xyz),3,-1).transpose(0,2,1)
 ferr=abs(t.sum(axis=0)).max();merr=abs(np.cross(xyz[:,None,:],t).sum(axis=0)).max()
 assert max(ferr,merr,res,rec)<2.e-6
 return (C+C.T)*.5,dict(level=level,ndof=K.shape[0],force_error=ferr,moment_error=merr,residual=res,reciprocity=rec)
def plan(j,ht,level):
 b=next(t for r,t in fitted()if r['id']==j)
 s=(.4,1.)[ht]
 b,c=b[0].short(s),b[1].short(s)
 d,cs,w=raw(j)[ht];cs=cs.copy()
 spec=list(pairs(b,c))
 u,meta=probe(b,level,-1,[v[1]for v in spec]);v,meta2=probe(c,level,0,[v[2]for v in spec])
 for i,(C,m) in enumerate([(u,meta),(v,meta2)]):
  index=i+2;delta=abs(C[:4,:4]-cs[index]).max()/abs(cs[index]).max()
  m.update(frame=j,height=['short','high'][ht],guide=i,relative_to_prism=delta)
  if level==1:assert delta<3.e-7,delta
  # Keep the rest of the system at the original resolution for local refinement.
  cs[index]=C[:4,:4]
 A=d['A'];R0=d['r'];B=A@block_diag(*cs)@A.T
 S=B+np.diag(np.r_[0.,d['L'][1:]/EA])
 g=[]
 for z,(name,w1,w2) in enumerate(spec):
  ids=[4+2*z,5+2*z];i1=np.mean(w1);i2=np.mean(w2)
  p=b.at(i1,1);q=c.at(i2,-1);L=np.linalg.norm(q-p);e=(q-p)/L
  X=d['q'].iloc[2]
  J=np.array([X.joint_x_m,X.joint_z_m])
  arm=(q[1]-J[1])*e[0]-(q[0]-J[0])*e[1]
  exit0=e[0]-e[1]*b.slope;exit1=e[0]-e[1]*c.slope
  valid=arm>0. and min(exit0,exit1)>0
  col=(A[:,8:12]@u[:4,ids]-A[:,12:16]@v[:4,ids])@(-e)
  self=e@(u[np.ix_(ids,ids)]+v[np.ix_(ids,ids)])@e
  if name=='fraction90':
   assert np.allclose(col,B[:,2],atol=1.e-17) and np.isclose(self,B[2,2],atol=1.e-18)
   assert np.isclose(arm,R0[2]) and np.isclose(L,d['L'][2])
  r=np.r_[R0,arm]
  H=np.block([[S,col[:,None]],[col[None,:],np.array([[self]])]])
  row=dict(frame=j,height=['short','high'][ht],level=level,contact=name,ht0=i1,ht1=i2,gap_mm=L*1000.,arm=arm,u_x=e[0],u_z=e[1],reference_arm=R0[2],valid=valid,
        exit_min=min(exit0,exit1),tip_compliance=self,clamp_limit=arm**2/self)
  assert np.linalg.eigvalsh(H)[0]>0
  g.append((row,H,r))
 return g,[meta,meta2]
def plans(j,level):
 home=OUT/'work/pad'
 home.mkdir(exist_ok=True,parents=True)
 q=home/f'{j}_{level}.json'
 if not q.exists():
  a=[plan(j,h,level)for h in range(2)]
  q.write_text(json.dumps(a,default=lambda x:x.tolist()if isinstance(x,np.ndarray)else x.item()))
 g,m=zip(*json.loads(q.read_text()))
 return [[(row,np.array(H),np.array(r))for row,H,r in side]for side in g],[*m[0],*m[1]]
def direct(H,R,ext,dgap,active):
 # Check a solution by solving equilibrium and displacement of the 10 mobile gaps.
 # The first two rotations are fixed, not applied moments.
 take=np.flatnonzero(active)
 a=H[np.ix_(take,take)]
 b=R[take]
 mat=np.block([[a,-b],[b.T,np.zeros((10,10))]])
 y=np.linalg.solve(mat,np.r_[-dgap[take],ext])
 w=np.zeros(13);w[take]=y[:len(take)]
 return w,y[len(take):]
def solve(data,f,mode,k,gap,check=False):
 row,H,r=data;H=H.copy()
 if mode=='body':
  H[-1,:]=H[:,-1]=0.
 if mode=='none':k=0.
 if k>0:H[-1,-1]+=r[-1]**2/k
 m=scale*M0()[2:];m[0]*=f
 R=np.zeros((13,10));R[2:12]=np.diag(r[2:12]);R[-1,0]=r[-1]
 z=np.zeros(13);z[2:12]=m/r[2:12]
 T=np.zeros((13,3));T[0,0]=1.;T[1,1]=1.;T[-1,2]=-1.;T[2,2]=r[-1]/r[2]
 b=np.zeros(13);b[-1]=-gap*.001
 A=T.T@H@T;d=T.T@(H@z+b)
 best=None
 # variables are bilateral distal tie tension, positive cord tension, positive contact force.
 # For bilateral bonding only the entry cord t2 >= 0 bounds the contact variable.
 limit=-m[0]/r[-1]if mode=='bond'else 0.
 for one,on in product([True,False],repeat=2):
  if k==0 and on:continue
  use=np.array([True,one,on])
  x=np.array([0.,0.,0. if on else limit])
  x[use]=np.linalg.solve(A[np.ix_(use,use)],-(d+A@x)[use])
  if x[1]<-1.e-8 or x[2]<limit-1.e-8:continue
  grad=A@x+d
  if (not one and grad[1]<-1.e-12)or (k>0 and not on and grad[2]<-1.e-12):continue
  objective=x@(A@x)/2+d@x
  if best is None or objective<best[0]:best=(objective,x,one,on)
 assert best is not None
 _,x,one,on=best
 F=z+T@x
 # Recover generalized rotations from the taut links or from the bilateral connector.
 g=H@F+b
 theta=(g[2:12]/r[2:12])
 if mode=='bond'and not on:theta[0]=g[-1]/r[-1]
 slack=g-R@theta
 err=abs(m-R.T@F).max()
 active=np.ones(13,dtype=bool);active[1]=one
 active[2]=mode!='bond'or on
 active[-1]=k>0 and (mode=='bond'or on)
 inactive=~active
 inactive[-1]=False
 slack_err=max(abs(slack[active]).max(),-min(0.,*slack[inactive])if inactive.any()else 0.,max(0.,slack[-1])if k and mode!='bond'else 0.)
 err_work=abs(m@theta-F@H@F-b@F)
 assert err<1.e-6 and slack_err<1.e-9 and err_work<1.e-7 and min(F[1:12])>=-1.e-8,(err,slack_err,err_work)
 check_error=np.nan
 if check:
  w,t=direct(H,R,m,b,active)
  check_error=max(abs(w-F).max()/max(abs(F)),abs(t-theta).max()/max(abs(theta)))
  assert check_error<1.e-7
 return dict(work=m@theta,contact_N=-F[-1],cord_N=F[2],rear_N=F[1],angle_deg=np.degrees(theta[0]),edge_active=(k>0 and on),cord_active=active[2],
   slack_mm=-slack[-1]*1000,eq_error=err,work_error=err_work,slack_error=slack_err,check_error=check_error,
   strain=max(F[1:12])/EA,peak_angle=np.degrees(abs(theta).max()))

def jobs():
 for f in [0.,.25,.50,1.,1.5]:
  yield f,'none',0.,0.
  for k in [2.e5,1.2e6,INF]:
   yield f,'body',k,0.
   yield f,'elastic',k,0.
   yield f,'bond',k,0.
   for gap in [.01,.1,.5,'empty']:yield f,'elastic',k,gap
def analyze(j,level):
 sets,qa=plans(j,level)
 report=[];geos=[]
 for pair in zip(*sets):
  geos.extend([t[0]for t in pair])
  if not all(t[0]['valid']for t in pair):continue
  a=pair[0][0]
  for f,mode,k,gap in jobs():
   if level!=1 and (f!=0. or gap!=0.):continue
   results=[solve(t,f,mode,k,t[0]['gap_mm']if gap=='empty' else gap,True)for t in pair]
   r=dict(frame=j,level=level,contact=a['contact'],drive=f,kind=mode,k=k,space=str(gap),gain=results[0]['work']/results[1]['work'])
   for h,x in zip(['s','h'],results):r.update({h+'_'+key:y for key,y in x.items()})
   r['within']=max(x['strain']for x in results)<=.01 and max(x['peak_angle']for x in results)<=2.
   if level==1 and mode in ('body','none'):
    base=baseline(j,f,scale,0.,k,'-',0.,False)
    r['baseline_error']=abs(base['sec']-r['gain'])
    assert r['baseline_error']<1.e-7,r
   report.append(r)
 print(j,level,len(report),'completed',flush=True)
 return report,geos,qa
def runner(args):return analyze(*args)
def main():
 from concurrent.futures import ProcessPoolExecutor
 jobs=[(0,1),(0,0),(0,2),(22,1),(30,1),(36,1)]
 if '--pilot'in sys.argv:jobs=jobs[:1]
 with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_JOBS',4))))as pool:out=list(pool.map(runner,jobs))
 d,g,q=[pd.DataFrame([u for a in out for u in a[i]])for i in range(3)]
 a=d.query("frame==0 and level==1 and drive==0 and k>1.e10 and space=='0.0'")
 p=a.query("kind=='elastic'")
 print(p[['contact','gain','s_contact_N','h_contact_N','s_angle_deg','h_angle_deg']].round(6).to_string(index=False))
 print(a.query("kind=='bond'")[['contact','gain','s_contact_N','h_contact_N']].round(6).to_string(index=False))
 if '--pilot'in sys.argv:return
 save(d,'Y_response');save(g,'Y_geometry');save(q,'Y_mesh')
 c=d.query("kind=='elastic' and contact=='fraction90' and space=='0.0'")
 v=c.merge(d.query("kind=='none' and contact=='fraction90'")[['frame','level','drive','gain']],on=['frame','level','drive'])
 diff=abs(v.gain_x-v.gain_y)
 main=p.query("contact=='fraction95'").iloc[0]
 empty=d.query("space=='empty'")
 rec=dict(Y1=bool(diff.max()<1.e-8),max_change=diff.max(),Y2=bool(main.gain<1.),Y2_gain=main.gain,free_gap_activated=int((empty.s_edge_active|empty.h_edge_active).sum()),free_gap_total=len(empty),invalid_patches=int((~g.valid).sum()),
  max_direct=d[['s_check_error','h_check_error']].max().max(),max_body=d.baseline_error.max(),valid_budget=int(d.within.sum()),cases=len(d))
 print(rec)
 write('Y_score',rec)
if __name__=='__main__':main()

"""Quasistatic follow-up. Prescribed cut torques determine segment tension
on the deformed line. Solve the coupled finite-rotation equilibrium of all the
uprights, retaining the earlier small translational compliance approximation.
All comparisons are mechanical challenges. There is no biological calibration.
"""
from mechanics import *
from scipy.optimize import root
from itertools import product
from scipy.linalg import block_diag
from functools import lru_cache
J=np.array([[0.,1.],[-1.,0.]])
def lock():
 p=ROOT/'history/freeze_v4/LOCK.json'
 assert digest(p)=='9fcac38ee85585876bc83b846ab7a6e47551c02629d39f415ed4fbc2df450053'
 for k,v in read_json(p)['files'].items():assert digest(p.parent/k)==v
class Active:
 def __init__(self,b,profile,load,match='native',cells=24,width=.040,ap=AP,end=5.,E=9.8e9,rootfrac=.34):
  n=len(b['nodes']);m=cells
  sta=loading(b,profile,match,load)
  self.sta=sta
  assert max(sta['pas']['T'])==0.
  self.target=sta['M'][:,1]
  assert self.target.min()>0.
  self.cuts=b['joints'][:,::2]
  self.roots=b['nodes'][:,::2].copy()
  self.roots[:,1]+=rootfrac*b['h0']
  self.upright=sta['act']['tips'][:,::2]
  self.d=self.upright[:,1]-self.roots[:,1]
  self.n=n;self.m=m
  assert self.d.min()>0
  self.shares=np.ones(n);self.shares[[0,-1]]=end
  self.w=width;self.ap=ap
  self.EI=E*width*ap**3/12*self.shares
  self.ds=self.d/cells
  self.tr=np.column_stack((2.60*1.2*self.d,self.d))/(self.shares[:,None]*width*ap*E)
  b0=np.eye(m)-np.eye(m,k=-1);b0[0,0]=np.sqrt(2.)
  self.K=(self.EI/self.ds)[:,None,None]*(b0.T@b0)
  self.M=np.diff(np.eye(n),axis=0)
 def forces(self,p,level,der=False):
  a=p[:-1]-self.cuts;b=p[1:]-self.cuts
  d=b-a
  det=np.sum((a@J.T)*b,axis=1)
  if np.any(det<=0) or np.any(d[:,0]<=0):raise ArithmeticError('invalid path')
  fac=level*self.target/det
  V=d*fac[:,None];F=-self.M.T@V
  if not der:return F
  A=np.eye(2)*fac[:,None,None]
  L=-A-V[:,:,None]*(b@J)[...,None,:]/det[:,None,None]
  R=A-V[:,:,None]*(a@J.T)[...,None,:]/det[:,None,None]
  A=np.zeros((self.n,2,self.n,2))
  k=np.arange(self.n-1)
  A[k,:,k,:]+=L;A[k,:,k+1,:]+=R;A[k+1,:,k,:]-=L;A[k+1,:,k+1,:]-=R
  return F,A.reshape(2*self.n,-1)
 def deflect(self,F,phi0=None):
  # At a given tip load solve each upright separately. Condense cell rotations
  # to the two tip compliances using its local symmetric tangent.
  h=self.ds[:,None];x=F[:,0,None];z=F[:,1,None]
  phi=np.zeros((self.n,self.m)) if phi0 is None else phi0.copy()
  for j in range(25):
   c,s=np.cos(phi),np.sin(phi)
   G=(self.K@phi[:,:,None])[:,:,0]-h*(x*c-z*s)
   H=self.K.copy();ii=np.arange(self.m)
   H[:,ii,ii]+=h*(x*s+z*c)
   V=np.stack([h*c,-h*s],axis=2)
   dq=np.linalg.solve(H,np.concatenate((-G[:,:,None],V),axis=2))
   if np.max(abs(dq[:,:,0]))<1.e-13:break
   phi+=dq[:,:,0]
  else:raise ArithmeticError('inner Newton')
  U=np.stack([h[:,0]*s.sum(axis=1),h[:,0]*c.sum(axis=1)],axis=1)
  p=self.roots+U+self.tr*F
  C=V.transpose(0,2,1)@dq[:,:,1:]
  C[:,[0,1],[0,1]]+=self.tr
  return p,phi,C,G,H
 def solve(self,schedule=(.125,.25,.5,.75,1.),check=False):
  p=self.upright.copy();phi=None;it=0;best=1.
  for lam in schedule:
   for j in range(18):
    it+=1
    F,A=self.forces(p,lam,True)
    q,phi,C,g,H=self.deflect(F,phi)
    res=p-q
    if np.max(abs(res))<2.e-12:break
    J0=np.eye(2*self.n)-np.einsum('ijk,ikl->ijl',C,A.reshape(self.n,2,-1)).reshape(2*self.n,-1)
    dp=-np.linalg.solve(J0,res.ravel()).reshape(-1,2)
    step=1.
    while step>2.e-6:
     try:
      trial=p+step*dp
      ff=self.forces(trial,lam)
      pp=self.deflect(ff,phi)[0]
      if np.linalg.norm(pp-trial)<np.linalg.norm(res):break
     except ArithmeticError:pass
     step*=.5
    if step<=2.e-6:raise ArithmeticError('line search')
    p=trial
   else:raise ArithmeticError('iteration limit')
   best=min(best,abs(np.diff(p[:,0])).min())
  assert np.min(np.linalg.eigvalsh(H))>0.
  info=dict(max_residual_m=abs(res).max(),max_rotation_residual_Nm=abs(g).max(),newton_iterations=it,min_dx_m=best)
  if check:
   # Direct force balance by globally solving all 44 end coordinates
   # with a numerical Jacobian, using separate cumulative-moment updates.
   from scipy.optimize import root
   def other(r):
    pt=r.reshape(-1,2)
    t=pt[1:]-pt[:-1]
    direction=t/np.linalg.norm(t,axis=1)[:,None]
    rx,rz=(pt[1:]-self.cuts).T
    v=(lam*self.target/(rz*direction[:,0]-rx*direction[:,1]))[:,None]*direction
    f=np.diff(np.vstack([np.zeros(2),v,np.zeros(2)]),axis=0)
    # The clamped half cell takes half of the first accumulated torque.
    h=self.ds[:,None];z=np.zeros_like(phi)
    for j in range(110):
     d=h*(f[:,0,None]*np.cos(z)-f[:,1,None]*np.sin(z))
     tor=np.cumsum(d[:,::-1],axis=1)[:,::-1]
     tor[:,0]*=.5
     w=np.cumsum(tor,axis=1)*h/self.EI[:,None]
     if abs(z-w).max()<1.e-14:break
     z=w
    else:raise ArithmeticError('secondary solver')
    out=self.roots+np.column_stack((np.sin(w).sum(1),np.cos(w).sum(1)))*h+self.tr*f
    return (pt-out).ravel()
   sec=root(other,self.upright.ravel(),tol=1.e-11)
   info['independent_max_tip_difference_m']=abs(sec.x-p.ravel()).max()
   info['independent_eq_m']=abs(sec.fun).max()
   assert info['independent_eq_m']<1.e-9 and info['independent_max_tip_difference_m']<1.e-8
   rng=np.random.default_rng(1429)
   v=rng.normal(size=p.shape);eps=1.e-7
   ana=A@v.ravel();fd=((self.forces(p+v*eps,lam)-self.forces(p-v*eps,lam))/(2*eps)).ravel()
   info['load_jacobian_rel']=np.linalg.norm(ana-fd)/np.linalg.norm(fd)
   assert info['load_jacobian_rel']<1.e-7
  return self.assess(p,F,phi,info,lam)
 def assess(self,p,F,phi,info,lam):
  d=np.diff(p,axis=0)
  l=np.linalg.norm(d,axis=1)
  v=d/l[:,None]
  arm=np.sum(v*((p[1:]-self.cuts)@J.T),axis=1)
  T=lam*self.target/arm
  load=v*T[:,None]
  assert abs(F+self.M.T@load).max()<1.e-6
  r=p-self.roots
  moment=np.sum(F*(r@J.T),axis=1)
  mint=2*phi[:,0]*self.EI/self.ds
  # The rotational rod and first-order shear/axial tip offset contribute separately.
  Mtr=np.sum((self.tr*F@J.T)*F,axis=1)
  assert np.max(abs(mint+Mtr-moment))<2.e-5
  a=self.w*self.ap*.7*self.shares
  stress=(np.abs(moment)*6/(a*self.ap)+abs(F[:,1])/a)/1.e6
  disp=np.linalg.norm(p-self.upright,axis=1)
  vals=info|dict(peak_kN=T.max()/1000,rigid_peak_kN=self.sta['T'].max()/1000,interior_moment_Nm=abs(moment[1:-1]).max(),
   interior_MPa=stress[1:-1].max(),end_MPa=stress[[0,-1]].max(),max_MPa=stress.max(),peak_stress_location=np.argmax(stress),max_offset_mm=disp.max()*1000,
   max_turn_deg=np.degrees(abs(phi).max()),min_arm_mm=1000.*arm.min(),min_span_mm=l.min()*1000,
   net_force_error_N=np.linalg.norm(F.sum(0)),net_moment_error_Nm=abs(np.sum(F*(p@J.T))),
   base_moment_error_Nm=abs(mint+Mtr-moment).max(),max_trans_moment_Nm=max(abs(Mtr)))
  df=pd.DataFrame(dict(guide=np.arange(self.n),rest_x_m=self.upright[:,0],rest_z_m=self.upright[:,1],
   deflected_x_m=p[:,0],deflected_z_m=p[:,1],tip_offset_mm=disp*1000,arm_m=np.r_[arm,np.nan],T_N=np.r_[T,np.nan],
   Fx_N=F[:,0],Fz_N=F[:,1],M_Nm=moment,axial_plus_bending_MPa=stress))
  return vals,df
def main():
 lock()
 b=read_basis();rows=[];details=[]
 for load,profile,m in product(('stand','pull'),('short','muscle'),[6,12,24,48,96]):
  label=dict(load=load,profile=profile,cells=m)
  vals,df=Active(b,profile,load,cells=m).solve(check=m==24)
  rows.append(label|vals)
  if m==24:details.append(df.assign(**label))
 d=pd.DataFrame(rows)
 csvout(d,RES/'active_equilibrium.csv')
 csvout(pd.concat(details),RES/'active_guides.csv')
 sel=d[d.cells==24]
 s=sel.set_index(['load','profile'])
 print(sel[['load','profile','peak_kN','rigid_peak_kN','interior_moment_Nm','interior_MPa','end_MPa','max_offset_mm','max_turn_deg','independent_max_tip_difference_m']].round(6).to_string(index=False))
 score={}
 for l in ('stand','pull'):
  lo=s.loc[(l,'short')];hi=s.loc[(l,'muscle')]
  score[l]=dict(A1=bool(hi.peak_kN/lo.peak_kN<.65),ratio=hi.peak_kN/lo.peak_kN,A2=bool(hi.interior_moment_Nm>lo.interior_moment_Nm),A3=bool(min(hi.max_MPa,lo.max_MPa)>100.))
 save_json(RES/'active_score.json',score);print(score)
if __name__=='__main__':main()

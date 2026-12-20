"""Finite rotations and relaxed tangent for a chain of shared, flexible spine tips.
Each post has nc inextensible rotation cells + vertical and shear end translations.
Guide potential exactly integrates constant cell orientations. Bending uses midpoint
sampling, with the first cell clamped across half an interval. Hessian includes
initial stress in both the links and their supports. All quantities SI.
"""
import numpy as np,pandas as pd
from scipy.linalg import block_diag,cho_factor,cho_solve
from scipy.optimize import minimize
from network import *
lock_hash='a0dd348db531669d07a98a41c17811ef1696e4102b710f6e40908151226da93a'
def check_lock():
 p=ROOT/'history/freeze_v3/LOCK.json'
 assert digest(p)==lock_hash
 for f,sha in read_json(p)['files'].items():assert digest(p.parent/f)==sha
J=np.array([[0.,1.],[-1.,0.]])
class Rods:
 def __init__(self,b,high=True,nc=24,pre=.03,ea=540000.,reg='trunk',w=WW,e=EB*RED,ap=AP,bas=.34):
  d,L,D,arm,tips,roots=line_geometry(b,high,base=bas,region=reg)
  self.m=nc;self.p=nc+2;self.n=len(L);self.N=len(d)*self.p
  self.d=d;self.ds=d/nc;self.roots=roots[:,::2];self.joints=b['joints'][:self.n,::2] if reg!='neck'else b['joints'][b['nd']:,::2]
  self.length=L;self.rest=(1-pre)*L;self.k=ea/L
  K=[]
  diff=np.eye(nc)-np.eye(nc,k=-1);diff[0,0]=np.sqrt(2.)
  for v in d:
   bend=diff.T@diff*(e*w*ap**3/12*nc/v)
   trans=np.diag([(5/6)*e/(2*1.30),e])*ap*w/v
   K.append(block_diag(bend,trans))
  self.K=block_diag(*K);self.ids=np.arange(self.N).reshape(-1,self.p)
  self.ii=self.ids[:,:nc].ravel()
 def state(self,y,q,full=True,taut=False):
  n,m,N=self.n,self.m,self.N
  Z=y.reshape(-1,self.p);phi=Z[:,:m];s=np.sin(phi);c=np.cos(phi)
  ds=self.ds
  tip=self.roots+np.column_stack((ds*s.sum(1),ds*c.sum(1)))+Z[:,m:]
  u=np.stack((np.cos(q),np.sin(q)),axis=1)
  R=np.stack((u,u@J),axis=1)
  rot=(R@(tip[1:]-self.joints)[:,:,None])[:,:,0]
  vec=rot-(tip[:-1]-self.joints);L=np.linalg.norm(vec,axis=1)
  if L.min()<=1.e-7:raise ArithmeticError('collapsed link')
  U=vec/L[:,None];ext=L-self.rest
  live=np.ones(n,dtype=bool) if taut else ext>0.
  force=self.k*ext*live
  bend=self.K@y
  energy=.5*(y@bend+force@ext)
  if not full:return energy
  # Link differentials with respect to both sets of tip variables and joint angles
  P=np.zeros((n+1,2,self.p));P[:,0,:m]=c*ds[:,None];P[:,1,:m]=-s*ds[:,None]
  P[:,:,m:]=np.eye(2)
  drv=R@P[1:];a=rot@J.T
  D=np.zeros((n,2,N+n))
  for i in range(n):
   D[i][:,self.ids[i]]=-P[i];D[i][:,self.ids[i+1]]=drv[i];D[i,:,N+i]=a[i]
  S=np.einsum('nij,ni->nj',D,U)
  grad=S.T@force;grad[:N]+=bend
  # Cartesian radial Hessian, split along/across each tie
  A=(self.k*live-force/L)[:,None]*S
  B=D.reshape(2*n,-1)
  H=S.T@A+B.T@(np.repeat(force/L,2)[:,None]*B)
  H[:N,:N]+=self.K
  v=U*force[:,None]
  F=np.vstack([-v,np.zeros(2)])+np.vstack([np.zeros(2),np.einsum('nji,nj->ni',R,v)])
  H[self.ii,self.ii]+=(-ds[:,None]*(F[:,0,None]*s+F[:,1,None]*c)).ravel()
  cross=np.einsum('ni,nij->nj',v@J,drv)
  for i in range(n):
   H[N+i,N+i]-=v[i]@rot[i]
   H[N+i,self.ids[i+1]]+=cross[i];H[self.ids[i+1],N+i]+=cross[i]
  return dict(U=energy,grad=grad,H=H,F=force,tips=tip,extension=ext,position=Z)
 def solve(self,q=None,y=None,taut=False):
  n,N=self.n,self.N
  if q is None:q=np.zeros(n)
  if y is None:y=np.zeros(N)
  for j in range(45):
   z=self.state(y,q,taut=taut);H=z['H'];g=z['grad'][:N]
   factor=cho_factor(H[:N,:N],lower=True)
   d=cho_solve(factor,-g);err=-g@d
   if err<2.e-19:break
   step=1.
   while step>1.e-7:
    val=self.state(y+step*d,q,False,taut)
    if val<=z['U']-step*err*1e-4+1.e-11*max(1.,abs(z['U'])):break
    step*=.5
   if step<=1.e-7:raise ArithmeticError('line search')
   y=y+step*d
  else:raise ArithmeticError('rod minimization unconverged')
  E=H[N:,N:]-H[N:,:N]@cho_solve(factor,H[:N,N:])
  assert np.linalg.norm(E-E.T)<1e-5
  return z|dict(y=y,tau=z['grad'][N:],tangent=E,iterations=j,error=np.sqrt(max(err,0.)),max_grad=abs(g).max())
 def independent(self,q):
  # Energy gradient via link forces projected on individual rotation cells. BFGS uses
  # bending Hessian whitening. It does not have access to the rod Newton Hessian.
  from scipy.linalg import solve_triangular
  B=solve_triangular(np.linalg.cholesky(self.K).T,np.eye(self.N),lower=False)
  c,s=np.cos(q),np.sin(q);ds=self.ds
  def cost(v):
   z=(B@v).reshape(self.n+1,-1)
   p=z[:,:self.m];x,h=self.roots.T+np.vstack([ds*np.sin(p).sum(1),ds*np.cos(p).sum(1)])+z[:,self.m:].T
   x0,h0=self.joints.T;r=x[1:]-x0;t=h[1:]-h0
   dx=x0+c*r+s*t-x[:-1];dh=h0+c*t-s*r-h[:-1]
   L=np.hypot(dx,dh);dl=np.maximum(0.,L-self.rest)
   f=dl*self.k/L;fx=f*dx;fh=f*dh
   u=np.r_[-fx,0]+np.r_[0,c*fx-s*fh];w=np.r_[-fh,0]+np.r_[0,s*fx+c*fh]
   g=np.column_stack([ds[:,None]*(np.cos(p)*u[:,None]-np.sin(p)*w[:,None]),u,w])
   return .5*(v@v+dl@(self.k*dl)),v+B.T@g.ravel()
  ans=minimize(cost,np.zeros(self.N),method='L-BFGS-B',jac=True,options=dict(gtol=1.e-10,maxiter=1200,maxcor=24,ftol=1.e-15,maxls=60))
  return B@ans.x,ans
def main():
 check_lock();b=read_basis();rows=[];tests=[];vals=[];details=[];nonlinear=[]
 for nc,levels in [(24,[.03,.001,.01,.06,.1]),(6,[.03]),(12,[.03]),(48,[.03])]:
  for high in [False,True]:
   straight=Rods(b,high,nc,pre=0.).solve(taut=True)['tangent']
   K0=net(b,high,model='shear')['K']
   linear_error=np.linalg.norm(straight-K0)/np.linalg.norm(K0)
   for bias in levels:
    a=Rods(b,high,nc,bias);z=a.solve();k=z['tangent'];meta=dict(high=high,cells=nc,shortening=bias)
    for i,v in enumerate(energies(k)):rows.append(dict(**meta,pattern=i+1,K_Nm_rad=v))
    eig=np.linalg.eigvalsh(k);E=z['U']
    vals.append(dict(**meta,energy_J=E,min_T_N=z['F'].min(),max_T_N=z['F'].max(),min_stiffness=eig[0],max_deflection_m=np.abs(z['tips'][:,0]-a.roots[:,0]).max(),max_angle_deg=np.rad2deg(abs(z['position'][:,:nc]).max()),linear_error=linear_error,iterations=z['iterations'],grad_norm=z['max_grad'],newton_residual=z['error']))
    if nc!=24 or bias!=.03:continue
    for j,(x0,z0)in enumerate(z['tips']):
     details.append(dict(**meta,guide=j,x_base=a.roots[j,0],z_base=a.roots[j,1],x_deformed=x0,z_deformed=z0,x_rest=a.roots[j,0],z_rest=a.roots[j,1]+a.d[j],T_next_N=z['F'][j] if j<a.n else 0.,neutral_holding_Nm=z['tau'][j] if j<a.n else 0.))
    for j in [1,4,13]:
     r=modes(13)[:,j-1];e=2.e-5
     plus=a.solve(r*e,z['y']);minus=a.solve(-r*e,z['y'])
     ana=r@k@r;fd=r@(plus['tau']-minus['tau'])/(2*e)
     fd2=(plus['U']-2*E+minus['U'])/e**2
     trial,ans=a.independent(r*e);s=a.state(trial,r*e)
     tests.append(dict(**meta,pattern=j,analytic=ana,torque_fd=fd,energy_fd=fd2,rel_torque=abs(fd/ana-1),rel_energy=abs(fd2/ana-1),lbfgs_iterations=ans.nit,independent_rel_energy=abs(ans.fun/plus['U']-1),independent_abs_tip_m=np.abs(plus['tips']-s['tips']).max(),independent_abs_torque_Nm=abs(r@(s['grad'][a.N:]-plus['tau']))))
    for j,amp,sg in product([1,2,4,8,13],[.025,.1,.25,.5,1.,2.,3.],[-1,1]):
     r=modes(13)[:,j-1];q=sg*np.radians(amp)*r/max(abs(r));s=a.solve(q,z['y'])
     nonlinear.append(dict(**meta,pattern=j,amp_deg=amp,sign=sg,engaged=sum(s['F']>1e-4),peak_N=max(s['F']),secant=q@(s['tau']-z['tau'])/(q@q),tangent=r@k@r,increment_J=s['U']-E-q@z['tau']))
 r=pd.DataFrame(rows);out=r.pivot(index=['cells','shortening','pattern'],columns='high',values='K_Nm_rad').reset_index().rename(columns={False:'low',True:'high'})
 out['ratio']=out.high/out.low
 csvout(out,RES/'rod_patterns.csv');csvout(pd.DataFrame(details),RES/'rod_neutral.csv');csvout(pd.DataFrame(nonlinear),RES/'rod_secants.csv')
 df=pd.DataFrame(vals);t=pd.DataFrame(tests);csvout(df,RES/'rod_equilibria.csv');csvout(t,RES/'rod_checks.csv')
 z=out.query("cells==24 and shortening==.03").ratio.values
 f=df.query("cells==24 and shortening==.03")
 ok=bool((f.min_stiffness>0).all()and(f.min_T_N>0).all())
 status=dict(scorable=ok,N1a=bool(z[0]>1.5)if ok else None,N1b=bool(z[-1]<.8)if ok else None,N1c=bool(np.any(z[:7]<1)and z[0]>1) if ok else None)
 save_json(RES/'rod_score.json',status)
 print(status);print(out.query('pattern in [1,13]').round(5).to_string(index=False));print(f.to_string(index=False));print('numerical errors',t.iloc[:,7:].max().to_dict())
 assert t.rel_torque.max()<1e-5 and t.rel_energy.max()<2e-5 and t.independent_abs_tip_m.max()<1e-6
if __name__=='__main__':main()
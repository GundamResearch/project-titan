"""Preloaded inclined-face supports. A local corotational joint connects two
elastic attachment patches. The support compliance itself remains linear.
"""
from bridge import *
from scipy.optimize import root
import sys
def confirm():
 p=ROOT/'history/freeze_v10/LOCK.json'
 assert digest(p)=='0aae3ffc83a99bbd4492d5d58c1bdd78f3c847a1a3b11fc26b7870b300ca8cd1'
 for f,sha in read_json(p)['files'].items():assert digest(p.parent/f)==sha
J2=np.array([[0.,1.],[-1.,0.]])
def dot(a,b):return np.sum(a*b,axis=-1)
def mv(A,x):return np.einsum('nij,nj->ni',A,x)
def diagblock(m):
 n,r,c=m.shape
 return (m[:, :, None, :] * np.eye(n)[:,None,:,None]).reshape(n*r,n*c)
@lru_cache(None)
def material(name,high,level=1):
 frame=pd.read_csv(DATA/'mount_route.csv').iloc[:11]
 v=frame[['x','z']].to_numpy()
 f,z=data()
 if level!=1:f=pd.read_csv(DATA/'outline_jobs.csv').query('level==@level')
 s='high'if high else 'low'
 f=f.query('case=="outline" and route==@s').sort_values('guide')
 bs=[Bar(t.x,t.z,t.h,t.a,WW,t.slope)for t in f.itertuples()]
 W=np.tile(np.eye(4),(1,16))/16.
 C=[W@z[str(k)]@W.T for k in f.job]
 if name=='extended':
  p=frame.iloc[0]
  a=Bar(p.x,p.z_arch_proxy,.9*(p.z_tip-p.z_arch_proxy),AP,WW,0.)
  if not high:a=a.short()
  bs=[a]+bs;C=[evaluate_bar(a,min(2,level),1)[0]]+C
 else:v=v[1:]
 return bs,v,C
class Series:
 def __init__(self,name,high,level=1,mult=1.):
  self.name=name;self.high=high
  bs,v,C=material(name,high,level)
  self.bs=bs;self.n=len(bs)-1;self.j=(v[:-1]+v[1:])*.5
  self.a=np.array([b.at(.9,1)for b in bs[:-1]])-self.j
  self.b=np.array([b.at(.9,-1)for b in bs[1:]])-self.j
  self.L=np.linalg.norm(self.b-self.a,axis=1)
  self.C=block_diag(C[0]/mult,*C[1:])[2:-2,2:-2]
  self.B=np.linalg.cholesky(self.C)
  self.h=np.array([b.h for b in bs])
  self.slope=np.array([b.slope for b in bs])
  self.area=.2*self.h*np.array([b.w for b in bs])*np.sqrt(1.+self.slope**2)
  self.foot=np.minimum(self.area[1:],self.area[:-1])
  self.ext=np.stack([self.h[:-1],self.h[1:]],axis=1)
  self.baseK=build_matrix(bs,v,[C[0]/mult,*C[1:]],1)
  self.label='high'if high else 'low'
 def state(self,u,q):
  uv=u.reshape(self.n,4);A=self.a+uv[:,:2];B=self.b+uv[:,2:]
  R=np.cos(q)[:,None,None]*np.eye(2)+np.sin(q)[:,None,None]*J2
  b=mv(R,B);x=b-A;L=np.linalg.norm(x,axis=1)
  e=x/L[:,None];vel=b@J2.T
  r=dot(vel,e)
  D=np.concatenate([-np.broadcast_to(np.eye(2),R.shape),R],axis=2)
  return L,e,vel,r,D,b,x
 def solve(self,EA,free,q=None,w0=None,tol=5e-12):
  if q is None:q=np.zeros(self.n)
  q=np.asarray(q);B=self.B
  v=np.zeros(len(B))if w0 is None else w0.copy()
  def evalq(v,linearize=True):
   u=B@v
   L,e,vel,r,D,b,x=self.state(u,q)
   k=EA/free;dl=np.maximum(0.,L-free);t=k*dl;f=t[:,None]*e
   pot=.5*(dot(v,v)+dot(dl,t))
   if not linearize:return pot
   grad=v+B.T@np.einsum('nik,ni->nk',D,f).ravel()
   G=(t/L)[:,None,None]*np.eye(2)+(k*(dl>0)-t/L)[:,None,None]*e[:,:,None]*e[:,None,:]
   H=D.transpose(0,2,1)@G@D
   Hv=np.eye(len(v))+B.T@diagblock(H)@B
   Hq=np.diag(dot(vel,mv(G,vel))-dot(f,b))
   t1=np.einsum('ni,nik->nk',vel,G@D)
   t1[:,2:]+=np.einsum('ni,nik->nk',f@J2,D[:,:,2:])
   Hqv=diagblock(t1[:,None,:])@B
   return pot,grad,Hv,Hq,Hqv,r*t,t,r,u,L,x
  for it in range(51):
   pot,grad,Hv,Hq,Hqv,M,T,r,u,L,x=evalq(v)
   err=np.max(abs(grad))
   if err<tol or (it>2 and err<2e-10):break
   dv=np.linalg.solve(Hv,grad)
   step=1.
   if err>1e-6:
    while evalq(v-step*dv,False)>pot-1e-4*step*(dv@grad)+1e-13*(1+pot):
     step*=.5
     if step<1.e-9:raise ValueError('relaxation failed')
   v-=step*dv
  assert err<1.e-7,err
  K=Hq-Hqv@np.linalg.solve(Hv,Hqv.T)
  sym=np.linalg.norm(K-K.T)/(1+np.linalg.norm(K))
  assert sym<1.e-9
  K=(K+K.T)*.5
  return dict(v=v,u=u,M=M,T=T,K=K,energy=pot,iter=it,gradient=err,arm=r,l=L,current=x,rel_sym=sym)
 def evaluate(self,EA,pre=.03,numerical=False):
  EA=np.broadcast_to(EA,(self.n,));free=(1.-pre)*self.L
  a=self.solve(EA,free)
  Q=a['K'];n=self.n
  R,L,F,_=self.baseK
  K0=R.T@np.linalg.solve(F+np.diag(L/EA),R)
  tiny=self.solve(EA,(1.-1.e-8)*self.L)
  baseerr=np.linalg.norm(tiny['K']-K0)/np.linalg.norm(K0)
  if tiny['T'].min()>0:assert baseerr<1.e-5
  eig=np.linalg.eigvalsh(Q)
  z=dict(EA_min_N=EA.min(),EA_max_N=EA.max(),min_footprint_mm2=self.foot.min()*1e6,
   norm_rel_material_limit=baseerr,max_abs_gradient=a['gradient'],smallest_eig=eig.min(),largest_eig=eig.max(),
   tension_min_N=a['T'].min(),tension_max_N=a['T'].max(),max_engineering_strain=max(a['T']/EA),
   max_mm=max(abs(a['u']))*1e3,max_disp_per_height=np.max(np.linalg.norm(a['u'].reshape(n,2,2),axis=2)/self.ext),
   probe_arm_min_m=min(a['arm']),exit_m=self.clearance(a['current']),slack=int(sum(a['T']==0)),iterations=a['iter'])
  if numerical:
   for size in [1.e-5,1.e-6,1.e-7]:
    mat=[];g=[]
    for e in np.eye(n)*size:
     plus=self.solve(EA,free,e,a['v']);minus=self.solve(EA,free,-e,a['v'])
     mat.append((plus['M']-minus['M'])/(2*size))
     g.append((plus['energy']-minus['energy'])/(2*size))
    z['fd_K_'+str(size)]=np.linalg.norm(np.array(mat).T-Q)/np.linalg.norm(Q)
    z['fd_M_'+str(size)]=np.linalg.norm(g-a['M'])/np.linalg.norm(a['M'])
   assert z['fd_K_1e-06']<5.e-5 and z['fd_M_1e-06']<5.e-5,z
  return a,z
 def clearance(self,vec):
  return min(np.min(vec[:,0]-self.slope[:-1]*vec[:,1]),np.min(vec[:,0]-self.slope[1:]*vec[:,1]))
 def demand(self,M,EA,fraction,initial=None):
  # The force along each link must supply a specified torque, making
  # tension computable directly from the current lever. No rest-length
  # assumption enters this equilibrium. Coordinates are in metres.
  n=self.n
  def fun(u,details=False):
   L,e,vel,r,D,b,x=self.state(u,np.zeros(n))
   T=M*fraction/r;F=e*T[:,None]
   err=u+self.C@np.column_stack([-F,F]).ravel()
   if not details:return err
   L0=L/(1.+T/EA);drop=1.-L0/self.L
   return dict(arm=r,tension=T,exit=self.clearance(x),fraction=fraction,length=L,free=L0,drop=drop,
    u=u,err_m=np.max(abs(err)),strain=T/EA)
  sol=root(fun,np.zeros(4*n)if initial is None else initial,method='hybr',options=dict(xtol=1.e-11))
  a=fun(sol.x,True)
  if not np.isfinite(sol.x).all() or a['err_m']>1.e-9:raise ValueError('inverse equilibrium failed')
  return a
 def limit(self,M,EA,cap=.03,slack=False):
  def margins(z):
   d={'shortening':cap-z['drop'].max(),'arm':min(z['arm']),'exit':z['exit']}
   if not slack:d['extension']=min(z['drop'])+1.e-11
   return d
  z0=self.demand(M,EA,1.e-6)
  if min(margins(z0).values())<0:
   why=min(margins(z0),key=margins(z0).get)
   return self.demand(M,EA,0.),why
  t0=1.e-6
  for t in np.r_[.0001,.0005,.001,.002,.005,np.arange(.01,1.001,.01)]:
   try:
    z=self.demand(M,EA,t,z0['u'])
    ok=min(margins(z).values())>=0
   except ValueError:ok=False
   if not ok:
    hi=t
    for _ in range(36):
     mid=(hi+t0)*.5
     try:
      z=self.demand(M,EA,mid,z0['u'])
      ok=min(margins(z).values())>=0
     except ValueError:ok=False
     if ok:z0=z;t0=mid
     else:hi=mid
    m=margins(z0);why=min(m,key=m.get)
    if m[why]>1e-7:why='branch'
    return z0,why
   z0=z;t0=t
  return z0,'full'

def gravity(b,model,case):
 prof='short'if not model.high else 'ligament'
 if case=='low':prof='short'
 if case=='high':prof='ligament'
 if case=='deep'and model.high:prof='muscle'
 mt='fixed' if case=='fixed' else 'native'
 return loading(b,prof,mt,'stand')['M'][10-model.n:10,1]
def monotonic(row,M,EA,pre):
 """Best guaranteed minimum share, allowing extra assistance at individual cuts,
 in the linear material problem. Check the closed form with a separate LP.
 """
 from scipy.optimize import linprog
 R,L,F,_=row.baseK
 S=F+np.diag(L/EA)
 H=np.diag(1/M)@R@np.linalg.solve(S,np.diag(L*pre))
 n=len(M)
 A=np.vstack([np.c_[-H,np.ones(n)],np.c_[H,np.zeros(n)]])
 sol=linprog(np.r_[np.zeros(n),-1.],A_ub=A,b_ub=np.r_[np.zeros(n),np.ones(n)],bounds=[(0,1)]*(n+1),method='highs')
 assert sol.success
 ratios=H.sum(1);valid=H.min()>=-1e-12 and ratios.max()<=1.
 if valid:assert abs(sol.x[-1]-min(ratios))<1e-7
 return dict(linear_min_ratio=ratios.min(),linear_max_ratio=ratios.max(),linear_lp_minimum=sol.x[-1],
   linear_all_upper=bool(valid),largest_neighbor_m_N=np.diag(S,1).max(),linear_min_influence=H.min())
def screen_inverse(m,M,EA,cap,slack):
 z,why=m.limit(M,EA,cap,slack)
 R,L,F,_=m.baseK;S=F+np.diag(L/EA)
 grad=(S@(M/R.diagonal()))/L
 small=m.demand(M,EA,1.e-6)
 err=max(abs(small['drop']/1.e-6-grad))
 assert err<1e-4
 cyc=m.solve(EA,z['free']);close=np.max(abs(cyc['M']-M*z['fraction']))/M.max()
 assert close<1e-7
 crit=int(np.argmin(grad)if why=='extension'else np.argmax(z['drop']))
 return dict(cap=cap,allow_slack=slack,balanced_fraction=z['fraction'],constraint=why,limiting_gap=crit+1,
    arm_min_m=min(z['arm']),exit_min_m=z['exit'],largest_shortening=max(z['drop']),smallest_shortening=min(z['drop']),
    rest_longer_mm=1000*max(0.,max(z['free']-m.L)),strain_max=max(z['strain']),
    max_disp_fraction=np.max(np.linalg.norm(z['u'].reshape(m.n,2,2),axis=2)/m.ext),max_tension_N=max(z['tension']),
    s_slope_min=grad.min(),s_slope_max=grad.max(),negative_slopes=sum(grad<0),check_slope_error=err,
    displacement_residual_m=z['err_m'],cycle_error=close)
def levels(u,v):
 small=min(u.foot.min(),v.foot.min());m=120e6
 return {'area':(540e3,540e3),'volume':(540e3,540e3*u.L.sum()/v.L.sum()),
  'common_foot':(m*small,m*small),'each_foot':(m*u.foot,m*v.foot),'low_EA':(120e3,120e3),'high_EA':(1.8e6,1.8e6)}
def main():
 confirm();b=dict(np.load(DATA/'mount_basis.npz'))
 forms=[];gaps=[];inverses=[];fits=[]
 for name in ['outline','extended']:
  for mult in [1.,2.,5.,10.]:
   rows=[Series(name,high,mult=mult) for high in (False,True)]
   S=weights(b,slice(10-rows[0].n,10))
   for rule,ea in levels(*rows).items():
    if mult!=1. and rule not in ['area','common_foot']:continue
    evalu=rule=='area'and mult==1
    for pre in [.005,.01,.03,.06,.1]:
     tag=dict(name=name,rule=rule,multiplier=mult,pre=pre)
     if mult!=1. and pre!=.03:continue
     Z=[]
     for row,E0 in zip(rows,ea):
      a,z=row.evaluate(E0,pre,numerical=evalu and pre==.03)
      Z.append(a)
      M=gravity(b,row,'native')
      label=tag|dict(route=row.label)
      bm=monotonic(row,M,E0,pre)
      ratios=a['M']/M
      forms.append(label|z|bm|dict(caudal_target_Nm=M[0],caudal_moment_Nm=a['M'][0],
         caudal_share=ratios[0],min_share=ratios.min(),max_share=ratios.max(),peak_gap=int(np.argmax(ratios))+1,
         min_gap=int(np.argmin(ratios))+1,max_rigid_share=max(pre/(1.-pre)*E0*np.diag(row.baseK[0])/M)))
      if pre==.03:
       R,L,F,_=row.baseK
       grad=(F+np.diag(L/E0))@(M/R.diagonal())/L
       for i in range(row.n):
        gaps.append(label|dict(gap=i+1,reference_m=row.L[i],foot_mm2=row.foot[i]*1e6,
          available_Nm=a['M'][i],target_Nm=M[i],fraction=ratios[i],tension_N=a['T'][i],
          arm_m=a['arm'][i],current_m=a['l'][i],shortening_slope=grad[i]))
       for case in (['native','fixed','low','high','deep'] if evalu else ['native']):
        load=gravity(b,row,case)
        for cap in ([.01,.03,.06,.1] if evalu and case=='native'else [.03]):
         for slack in [False,True]:
          inv=screen_inverse(row,load,E0,cap,slack)
          inverses.append(label|dict(body=case)|inv)
     l,h=[z['K']for z in Z]
     for k in (0.,1.2e5,1.2e6):
      A,B=[v+np.eye(len(v))*k for v in (l,h)]
      stable=min(np.linalg.eigvalsh(A).min(),np.linalg.eigvalsh(B).min())>0
      for test in ['gravity','pull','first','last']:
       p=S[test]
       ans=field(np.linalg.inv(A),np.linalg.inv(B),p)if stable else {}
       fits.append(tag|dict(k_joint=k,load=test,imposed=p@B@p/(p@A@p),stable=stable)|ans)
 a=pd.DataFrame(forms);c=pd.DataFrame(inverses);d=pd.DataFrame(fits)
 for f,y in [('restlength_uniform',a),('restlength_inverse',c),('restlength_tangents',d),('restlength_gaps',pd.DataFrame(gaps))]:
  csvout(y,RES/(f+'.csv'))
 primary='rule=="area" and multiplier==1 and pre==.03'
 z=d.query(primary+' and k_joint==0 and load=="gravity"').set_index('name')
 v=a.query(primary);u=c.query(primary+' and body=="native" and cap==.03 and not allow_slack')
 T=u.query("name=='extended'").set_index('route')
 score=dict(R1=bool(z.stable['outline']and z.force_gain['outline']<1),R2=bool(z.stable['extended']and z.force_gain['extended']>1),
  R3=bool((v.caudal_share<1.).all()),R4=bool((u.balanced_fraction<.5).all()and not (u.constraint=='branch').any()),
  R5=bool(T.balanced_fraction['high']>T.balanced_fraction['low']))
 save_json(RES/'restlength_score.json',score)
 print(score)
 print(v[['name','route','min_share','max_share','linear_lp_minimum','max_disp_per_height','fd_K_1e-06']].round(8).to_string(index=False))
 print(z[['stable','force_gain','imposed']])
 print(c.query(primary+' and body=="native" and cap==.03')[['name','route','allow_slack','balanced_fraction','constraint','limiting_gap','rest_longer_mm','s_slope_min']].round(6).to_string(index=False))
if __name__=='__main__':main()

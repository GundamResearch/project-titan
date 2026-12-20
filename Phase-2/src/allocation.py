"""Free unforced boundary. Select one attachment per gap or optimize a distributed field.
Dynamic programming plus an exact convex relaxation with a material interpretation.
"""
from two_levels import *
from scipy.optimize import minimize
from scipy.linalg import LinAlgWarning
from scipy.optimize import brentq
import warnings
def candidate(m):
 return np.linspace(.10,.90,m)
def assemble(c):
 h,a,w,s,l,m=c
 z=candidate(m)
 C,q=evaluate_bar(Bar(0.,0.,h,a,w,s),l,m,[(t-.1,t+.1)for t in z])
 return dict(C=C.tolist(),**q)
def schedules():return [(j,n,17)for j,n in schedule()]+[(0,1,33)]
def build(sched):
 q=sorted(set(task(t.short(f),n)+(m,)for j,n,m in sched for t in structure()[0][j][3:] for f in (.4,1.)))
 data=batch(assemble,q,'distributed',5)
 z=pd.DataFrame([{k:v for k,v in r.items()if k!='C'}for r in data])
 save(z,'allocation_solves')
 return {k:np.array(r['C'])for k,r in zip(q,data)}
def system(j,n,f,m,q,geometry=None):
 a,v,mom=structure()
 bars=[t.short(f)for t in a[j][3:]]if geometry is None else [t.short(f)for t in geometry]
 size=len(mom)*m
 length=np.empty((9,m));r=np.empty_like(length);margin=r.copy()
 A=np.zeros((size,4*m*len(bars)))
 for i,(x,y,J)in enumerate(zip(bars,bars[1:],v[3:])):
  for t,h in enumerate(candidate(m)):
   u,w=x.at(h,1),y.at(h,-1);l=np.linalg.norm(u-w);e=(w-u)/l
   margin[i,t]=min(e[0]-x.slope*e[1],e[0]-y.slope*e[1])
   length[i,t]=l
   r[i,t]=e[0]*(u[1]-J[1])-e[1]*(u[0]-J[0])
   k=i*m+t;c=k*4
   A[k,c+2:c+4]=-e;A[k,c+4*m:c+4*m+2]=e
 C=block_diag(*(q[task(b,n)+(m,)]for b in bars))
 B=A@C@A.T
 assert np.min(r)>0 and np.min(margin)>0,(r.min(),margin.min())
 assert np.linalg.eigvalsh(B)[0]>-1.e-15
 return dict(B=B,r=r,L=length,exit=margin,moment=mom,grid=candidate(m))
def run():
 q=build(schedules())
 for j,n,m in schedules():
  for f in [.4,1.]:
   t=system(j,n,f,m,q)
   print(j,n,f,m,t['exit'].min(),t['r'].min(),flush=True)
if __name__=='__main__'and '--plan'in sys.argv:
 run()
 sys.exit(0)

def fixed(t,hs,budget,mix=1.,stiff=1.,factor=1.):
 # each x_ij is the share of the prescribed positive moment of joint i on path j
 take=np.array([np.where(abs(t['grid']-h)<1.e-8)[0][0]for h in hs])
 use=(t['r'].shape[1]*np.arange(9)[:,None]+take).ravel()
 L=t['L'][:,take];r=t['r'][:,take]
 solo=t['moment'][:,None]/r
 q=solo.ravel()
 C=t['B'][np.ix_(use,use)]*np.outer(q,q)/stiff
 ind=np.repeat(np.arange(9),len(take))
 C*=np.where(ind[:,None]==ind[None,:],1.,mix)
 v=L*solo/np.sqrt(budget[:,None]*factor)
 D=block_diag(*[np.outer(w,w)for w in v])
 return dict(Q=D+C,C=C,D=D,solo=solo,L=L,r=r,v=v,hs=np.array(hs),budget=budget*factor)
def dp(Q):
 m=len(Q)//9
 d=Q.diagonal().reshape(9,m)
 ids=np.repeat(np.arange(9),m)
 assert abs(Q[abs(ids[:,None]-ids)>1]).max()<1.e-14
 cost=d[0].copy();src=[]
 for i in range(1,9):
  v=cost[:,None]+2*Q[(i-1)*m:i*m,i*m:(i+1)*m]
  src.append(v.argmin(0))
  cost=d[i]+v.min(0)
 p=[cost.argmin()]
 for j in src[::-1]:p.append(j[p[-1]])
 best=np.eye(m)[p[::-1]]
 w=best.ravel()@Q@best.ravel()
 assert abs(cost.min()-w)<1.e-10
 return w,best
def continuous(Q,allowed=None):
 m=len(Q)//9
 if allowed is None:allowed=np.ones((9,m),bool)
 assert allowed.any(axis=1).all()
 # Feasible working-set algorithm. Equality-constrained minimization on the current
 # face, exact ratio test toward the solution, then add a violating column.
 allow=allowed.ravel()
 x=np.zeros(len(Q))
 seed=np.argmin(np.where(allowed,np.diag(Q).reshape(9,m),np.inf),axis=1)
 x[np.arange(9)*m+seed]=1.
 active=x>0
 A=np.repeat(np.eye(9),m,axis=1)
 for step in range(2500):
  i=np.flatnonzero(active)
  H=Q[np.ix_(i,i)];a=A[:,i]
  M=np.block([[H,-a.T],[a,np.zeros((9,9))]])
  y=np.linalg.solve(M,np.r_[np.zeros(len(i)),np.ones(9)])
  z=y[:-9]
  if np.min(z)<-1.e-10:
   u=x[i]
   below=np.flatnonzero(z<-1.e-10)
   alpha=u[below]/(u[below]-z[below])
   at=alpha.argmin()
   x[i]+=alpha[at]*(z-x[i]);x[i[below[at]]]=0.
   active[i[below[at]]]=False
   assert np.min(x)>-1.e-8
   continue
  x[i]=np.maximum(0.,z)
  g=(Q@x).reshape(9,m)
  grad=np.where(allowed,g,np.inf)
  obj=x@(Q@x)
  # Tangent minimum over the product of simplices bounds the unknown optimum.
  loss=2.*(obj-grad.min(axis=1).sum())
  if loss<1.e-10*obj:
   assert min(x)>=0 and np.max(abs(A@x-1.))<1.e-9 and loss>-1.e-9
   return obj,x.reshape(9,m),max(loss,0.),step+1
  v=(grad-y[-9:,None]).ravel()
  v[active]=np.inf
  j=np.argmin(v)
  assert np.isfinite(v[j]) and v[j]<0
  active[j]=True
 raise RuntimeError('convex allocation failed')
def resources(d,x):
 a=d['solo']*x*d['L']
 return a/a.sum(axis=1,keepdims=True)
def transfer(d,alpha):
 # alpha allocates EA * L. Once fixed, the axial cost becomes diagonal.
 v=d['v'];ok=alpha>1.e-12
 Q=d['C']+np.diag(np.divide(v*v,alpha,out=np.zeros_like(v),where=ok).ravel())
 u,x,loss,it=continuous(Q,ok)
 return u,x,loss
def uniform(Q):
 m=len(Q)//9
 u=np.tile(np.eye(m),(1,9))
 return ((u@Q)*u).sum(axis=1)
def optimize(d):
 Q=d['Q'];hs=d['hs']
 w,x=dp(Q)
 one=uniform(Q)
 enum_err=0.
 if len(hs)==2:
  u=np.eye(2)[np.array(list(product(range(2),repeat=9)))].reshape(512,-1)
  q=((u@Q)*u).sum(axis=1)
  enum_err=abs(q.min()-w)
  assert enum_err<1.e-10
 b,y,gap,it=continuous(Q)
 a=resources(d,y)
 w2,xy,err=transfer(d,a)
 assert abs(w2-b)<1.e-8 and w>=b-1.e-10 and one.min()>=w-1.e-10
 lower=np.linalg.eigvalsh(Q)[0]
 H=d['C'];link=d['D']
 assert lower>-1.e-12
 def profile(z):
  # For every loaded band the optimal strain is common within its gap.
  vf=(z*d['solo']*d['L']).sum(1)/d['budget']
  return vf.max()
 def energy(z,m):return z.ravel()@m@z.ravel()
 data=dict(best_uniform=one.min(),uniform_level=hs[one.argmin()],upper=one[-1],one=w,split=b,linear_gap=gap,transfer_check=w2,enum_err=enum_err,
       re_solve_error=abs(w2-b),iterations=it,positive_min=lower,split_active=(y>1.e-8).sum(),
       one_post=energy(x,H),one_links=energy(x,link),split_post=energy(y,H),split_links=energy(y,link),
       strain_one=profile(x),strain_split=profile(y),split_saving=(w-b)/w)
 paths=pd.DataFrame([dict(gap=i+1,height=h,chosen=int(x[i,j]),moment_share=y[i,j],volume_share=a[i,j],
     span=d['L'][i,j],arm=d['r'][i,j],force=y[i,j]*d['solo'][i,j])for i,j in zip(*np.where(x+y>1.e-10))for h in [hs[j]]])
 return data,paths,a,x


def options(j,n,m):
 base=candidate(m)
 for h in [[.5,.9],[.25,.5,.7,.9],base]:
  yield ('primary',h,1.,1.,1.,'common')
 if n!=1 or m!=17:return
 for a in [.25,.4,.5,.6,.7,.75,.8,.85]:
  yield ('floor',base[base+.00001>=a],1.,1.,1.,'common')
 for a in [0.,.25,.50,.75,.9,.95]:
  yield ('cross',base,a,1.,1.,'common')
 for a in [.125,.25,.5,2.,4.,8.]:
  yield ('amount',base,1.,1.,a,'common')
 for a in [.25,.50,2.,4.]:
  yield ('modulus',base,1.,a,1.,'common')
 for a in ['native_light','native_heavy','equal_light','equal_heavy']:
  yield ('mass',base,1.,1.,1.,a)
def apply_mass(d,load):
 from sweep import weights
 q,m=weights()
 i=1 if load.endswith('light')else 2
 return {**d,'moment':q[i]*.02/(m[i-1]if load.startswith('equal')else 1.)}
def full():
 q=build(schedules())
 out=[];cases=[];alloc=[];geom=[]
 for j,n,m in schedules():
  a,b=[system(j,n,f,m,q)for f in (.4,1.)]
  budget=EA*b['L'][:,-1]
  for z,t in zip(('short','high'),(a,b)):
   geom.append(dict(frame=j,level=n,grid=m,height=z,min_arm=t['r'].min(),min_exit=t['exit'].min(),min_length=t['L'].min(),max_length=t['L'].max(),budget=budget.sum()))
  for name,hs,u,e,w,load in options(j,n,m):
   num=len(cases)+1
   stamp=dict(case=num,frame=j,level=n,grid=m,design=name,positions=len(hs),floor=hs[0],coupling=u,modulus=e,amount=w,loading=load)
   sysm=[fixed(t,hs,budget,u,e,w)for t in (a,b if load=='common'else apply_mass(b,load))]
   p=[optimize(d)for d in sysm]
   for i,z in enumerate(('short','high')):
    entry,tab,vol,one=p[i]
    other=p[1-i]
    # Opposite form's fractional position choice and its best volume allocation.
    Wsingle=other[3].ravel()@sysm[i]['Q']@other[3].ravel()
    Wmix=transfer(sysm[i],other[2])[0]
    assert Wsingle>=entry['one']-1.e-9 and Wmix>=entry['split']-1.e-9
    entry.update(other_single=Wsingle,other_split=Wmix)
    out.append(dict(**stamp,height=z,**entry))
    if name=='primary':
     tab['case']=num;tab['height_state']=z
     alloc.append(tab)
   low,high=p[0][0],p[1][0]
   y={k:low[k]/high[k]for k in ['upper','best_uniform','one','split']}
   cases.append(dict(**stamp,**y,short_policy=low['split']/high['other_split'],high_policy=low['other_split']/high['split'],
     short_one=low['one']/high['other_single'],high_one=low['other_single']/high['one'],
     high_drop=high['split_saving'],short_drop=low['split_saving']))
 W=pd.DataFrame(out);C=pd.DataFrame(cases)
 save(pd.DataFrame(geom),'allocation_geometry');save(W,'allocation_work');save(C,'allocation_gain');save(pd.concat(alloc),'allocation_design')
 sample=C.query("frame==0 and design=='primary' and grid==17 and level==1 and positions==17").iloc[0]
 ans=dict(U1=bool(sample.one>1),U2=bool(sample.split>1),U3=bool(sample.high_drop>=.05),one=sample.one,split=sample.split,
  short_drop=sample.short_drop,high_drop=sample.high_drop,linear_gap=W.linear_gap.max(),min_eigen=W.positive_min.min(),
  error_reassigned=W.re_solve_error.max(),error_enumerate=W.enum_err.max(),n=len(W))
 print(ans)
 print(C.query('design=="primary" and positions>=17')[['frame','grid','level','upper','one','split','high_drop','short_policy','high_policy']].round(5))
 print(C.query('frame==0 and design=="floor"')[['floor','one','split']].round(5))
 (PROD/'allocation_score.json').write_text(json.dumps(ans,indent=2,default=lambda x:x.item(),allow_nan=False))
if __name__=='__main__':full()

"""Work-neutral mass budgets for an assigned distribution of additional tissue.
M uses the W endpoints. Contact interpolation refers to forces on fixed corners.
The core solves all weights in the same five-rule hull at every sample.
"""
from continuous_work import *
from scipy.optimize import brentq
import time

def checkpoint():
 q=ROOT/'history/freeze_v11/LOCK.json'
 assert digest(q)=='fb6e3fb62370b4311899274437804daeeb647faebc210ec43b5d76a83ee87e62'
 for f,h in read_json(q)['files'].items():assert digest(q.parent/f)==h

def passive(b,theta,low):
 route,EA,system,C=topology(b,low,'volume',end_count=1)
 S=system['S'];L,arm=lengths(b,route,theta)
 # Same extension law and same compliance as W.
 target=L-.97*route['length']
 T=np.linalg.solve(S,target.T).T
 U=np.linalg.cholesky(S)
 for i in np.flatnonzero(T.min(1)<-1.e-8):
  T[i]=nnls(U.T,np.linalg.solve(U,target[i]),maxiter=200)[0]
 res=T@S-target
 assert T.min()>=-1.e-7 and res.min()>=-1.e-7 and np.max(abs(T*res))<1.e-4
 return T*arm

def assemble(b,p,pattern,amp,phase,n,key,all_splits=True):
 a,theta,tau,rates,_,_=articulated(b,key,'native',p,n,amp,phase,pattern)
 for foot,shift in [('l',0.),('r',.5)]:
  a[foot]['stance']=np.abs((a['u']+shift+.5)%1-.5)<.5*p['duty']-1.e-9
 if a['F'][:,2].min()<=0 or support(a['l'],a['r'],a['zmp'],p).min() < -1e-8:return
 power=[];fg=[]
 for split in (SPLITS if all_splits else SPLITS[:1]):
  inv,fd,_=inverse(key,'native',n,p,b,system=a,split=split)
  if inv['max_mu']>.65:return
  c=corner_forces(a['l'],a['r'],a['zmp'],a['F'],a['yaw'],p,split)
  assert c['minimum'].min()>=-1.e-7 and (norm(c['friction'])-.65*c['normal']).max()<1.e-5
  assert inv['max_Ferror_N']<1.e-5 and inv['max_Merror_Nm']<1.e-5
  P=np.column_stack([fd[f'{side}_{joint}_power_W']for side in ['L','R']for joint in ['mtp','ankle','knee','hip']])
  fg.append(np.concatenate([c['friction'],c['normal'][:,:,None]],axis=-1))
  power.append(P)
 return dict(m=a['m'],force=a['F'],moment=a['M'],G=np.stack(fg,axis=1),xy=c['xy'],
             leg=np.stack(power,axis=1),tau=tau,th=theta,dq=rates,raw=a)

def geometry_mix(b,t):
 # Segment tensors low + t*(passive high - low). Use this route for the direct audit.
 u=.10*t
 return (.90*t/(1.-u),u)

def pair_fields(b,p,pat,amp,ph,n):
 L=assemble(b,p,pat,amp,ph,n,'short')
 H=assemble(b,p,pat,amp,ph,n,'ligament')
 assert L is not None and H is not None
 assert np.max(abs(L['th']-H['th']))==0 and np.max(abs(L['dq']-H['dq']))==0
 Pl=passive(b,L['th'],True)
 Ph=passive(b,L['th'],False)
 low=(L['tau']+Pl)*L['dq']
 up0=(L['tau']+Ph)*L['dq']
 up1=(H['tau']+Ph)*H['dq']
 return L,H,low,up0,up1,Ph

def work_family(L,H,low,up0,up1,dt):
 U=L['leg'];V=H['leg']
 # Single stance and any identical choices can be integrated directly.
 two=np.any((U[:,1:]!=U[:,:1]) | (V[:,1:]!=V[:,:1]),axis=(1,2))
 A=U[two];B=V[two]
 P=np.r_[U[~two,0].ravel(),up0.ravel()]
 Q=np.r_[V[~two,0].ravel(),up1.ravel()]
 ref=np.maximum(U[~two,0],0).sum()+np.maximum(low,0).sum()
 # Affine rows which stay positive or negative over all t cost O(1) per query.
 kink=((P<0)!=(Q<0))
 const=dt*(np.maximum(P[~kink],0).sum()-ref)
 slope=dt*(np.maximum(Q[~kink],0).sum()-np.maximum(P[~kink],0).sum())
 base=P[kink];gain=Q[kink]-base
 def solo(t):return const+t*slope+dt*np.maximum(base+gain*t,0.).sum()
 def direct(t):
  return solo(t)+dt*(positive(A+t*(B-A))-positive(A)).sum(0)
 def extremum(t,earliest,bound=False):
  Z=A+t*(B-A);X,Y=(A,Z) if earliest else (Z,A)
  s=-1 if earliest else 1
  val=envelope(X,Y) if bound else minimize(X,Y)['common']
  return solo(t)+s*dt*val.sum()
 return direct,extremum,int(two.sum())

def ascend(fn):
 assert fn(0.)<0 and fn(1.)>0,(fn(0.),fn(1.))
 r=brentq(fn,0.,1.,xtol=2.e-10,rtol=1.e-12)
 if abs(fn(r))>1.e-5:raise ValueError('unresolved root')
 return r

def outer_bound(fn,r,early,m):
 sign=-1. if early else 1.
 # The supporting inequality must prove a strict sign at the reported mass.
 # For individual weight sequences, convexity extends the test to the whole exterior.
 step=.002/m
 for attempt in range(20):
  q=np.clip(r+sign*step,0.,1.)
  v=fn(q,early,True)
  if sign*v>1.e-7:
   a=r
   for i in range(5):
    mid=(a+q)/2
    near=fn(mid,early,True)
    if sign*near>1.e-7:q,v=mid,near
    else:a=mid
   return q,v
  step*=2.5
 raise ArithmeticError('could not enclose threshold')

def solve(case):
 pat,amp,ph,n=case
 b,p=setup();dt=p['period']/n
 L,H,low,up0,up1,Ph=pair_fields(b,p,*case)
 m=H['m']-L['m']
 thin=mix(b,*PROFILES['sail'])[0][0,0]-L['m']
 g,f,dual=work_family(L,H,low,up0,up1,dt)
 assert np.ptp(g(0.))<1.e-7
 reference=ascend(lambda t:g(t)[0])
 early=ascend(lambda t:f(t,True))
 late=ascend(lambda t:f(t,False))
 assert 0<early<=reference+1.e-7 and reference<=late+1.e-7 and late<1
 lo,vlo=outer_bound(f,early,True,m)
 hi,vhi=outer_bound(f,late,False,m)
 assert 0<=lo<=early<=late<=hi<=1
 t=thin/m
 z=dict(pattern=pat,amp=amp,phase=ph,n=n,marginal_kg=m,thin_kg=thin,at_zero_J=g(0.)[0],at_end_J=g(1.)[0],
        end_min_J=f(1.,False),end_max_J=f(1.,True),reference_kg=reference*m,first_kg=early*m,last_kg=late*m,
        first_lower_kg=lo*m,last_upper_kg=hi*m,proof_at_lower_J=vlo,proof_at_upper_J=vhi,
        thin_amount_J=g(t)[0],thin_amount_min_J=f(t,False),thin_amount_bound_J=f(t,False,True),
        thin_amount_max_J=f(t,True),n_variable=dual)
 # A different mass distribution at exactly the same number of kilograms.
 S=assemble(b,p,pat,amp,ph,n,'sail',False)
 z.update(thin_ok=S is not None)
 if S is not None:
  z.update(thin_body_J=dt*(np.maximum(S['leg'][:,0],0).sum()-np.maximum(L['leg'][:,0],0).sum()
          +np.maximum((S['tau']+Ph)*S['dq'],0).sum()-np.maximum(low,0).sum()))
 for i,split in enumerate(SPLITS):
  z[split+'_kg']=ascend(lambda t:g(t)[i])*m
 curves=[]
 if n==4800:
  for t in np.linspace(0.,1.,21):
   w=g(t)
   r=dict(pattern=pat,amp=amp,phase=ph,portion=t,added_kg=t*m,low_J=f(t,False),high_J=f(t,True))
   r.update({split+'_J':w[i] for i,split in enumerate(SPLITS)})
   curves.append(r)
 return z,curves

def main():
 checkpoint()
 source=pd.read_csv(RES/'force_mixtures.csv')
 cases=[(r.pattern,r.amp,r.phase,int(r.n))for r in source.itertuples() if r.n in (4800,9600)]
 assert len(cases)==94
 out=[];lines=[]
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  for z,c in pool.map(solve,cases):
   out.append(z);lines+=c
   if len(out)%12==0:print(len(out),'M cases',flush=True)
 df=pd.DataFrame(out);curves=pd.DataFrame(lines)
 df['spread']=df.last_kg/df.first_kg
 df['spread_bound']=df.last_upper_kg/df.first_lower_kg
 assert min(df.first_lower_kg)>0 and max(df.proof_at_lower_J)<0 and min(df.proof_at_upper_J)>0
 d=df.query('n==4800')
 h=df.query('n==9600')
 cols=['pattern','amp','phase','n']
 m=df.merge(source,on=cols,validate='one_to_one')
 assert len(m)==94
 for a,c in [('at_zero_J','route_low_body_J'),('at_end_J','reference_J'),('end_min_J','common_min_J'),('end_max_J','common_max_J')]:
  assert abs(m[a]-m[c]).max()<1e-5,(a,abs(m[a]-m[c]).max())
 assert len(d)==d.thin_kg.size==47 and d.thin_ok.sum()>0
 score=dict(M1=bool((d.reference_kg<d.thin_kg).all()),
  M2=True if min(d.thin_amount_min_J)<0 else False if min(d.thin_amount_bound_J)>0 else None,
  M3=True if (d.spread>2).sum()>=24 else False if (d.spread_bound>2).sum()<24 else None,
  M4=bool((d[d.thin_ok].thin_body_J>0).all()),
  more_than_twice=int((d.spread>2).sum()),thin_ok=int(d.thin_ok.sum()),above_thin=int((d.thin_amount_min_J<0).sum()),
  max_gap_first_kg=max(d.first_kg-d.first_lower_kg),max_gap_last_kg=max(d.last_upper_kg-d.last_kg))
 ref=d.merge(h,on=cols[:3],suffixes=('_a','_b'),validate='one_to_one')
 for key in ['first_kg','last_kg','reference_kg','thin_body_J','thin_amount_J']:
  score['refinement_'+key]=abs(ref[key+'_a']-ref[key+'_b']).max()
 score['thin_ok_flips']=int((ref.thin_ok_a!=ref.thin_ok_b).sum())
 print(d[['first_lower_kg','first_kg','reference_kg','last_kg','last_upper_kg','spread','thin_body_J','thin_amount_J','thin_amount_min_J']].agg(['min','median','max']).T.round(5))
 print(score)
 csvout(df,RES/'work_parity.csv')
 csvout(curves,RES/'work_parity_curves.csv')
 save_json(RES/'work_parity_score.json',score)
if __name__=='__main__':main()
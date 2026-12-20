"""Exact finite-dimensional mixing of whole corner-force fields.
Compute extrema of integrated positive joint work with time-variable, potentially
discontinuous mixing weights. No new kinematics or mass fitting.
"""
from robust_work import *
from contact_bound import envelope
from itertools import combinations
from scipy.optimize import linprog
def lock():
 p=ROOT/'history/freeze_v9/LOCK.json'
 assert digest(p)=='3fcfe43da094dd5d4634ea88366520ce5caa326844654e5a845e1773bce0e688'
 for name,sha in read_json(p)['files'].items():assert digest(p.parent/name)==sha
def positive(P):return np.maximum(P,0.).sum(-1)
def candidates(P,tol=1.e-9):
 """Vertices of sign cells of P on the simplex, excluding original corners.
 A vertex with m+1 strictly positive weights needs m independent zero powers.
 Any strictly interior zero on that face has coefficients of both signs
 unless redundant. No division by a power near zero without row scaling.
 """
 n,s,j=P.shape
 both=(P.min(axis=1)<-tol)&(P.max(axis=1)>tol)
 nact=both.sum(1)
 for m in range(1,min(s,1+nact.max(initial=0))):
  idx=np.nonzero(nact>=m)[0]
  active=both[idx]
  # Collect all feasible intersections over a support of m+1 corners.
  cols=np.asarray(list(combinations(np.flatnonzero(active.any(0)),m)))
  ii,kk=np.nonzero(active[:,cols].all(2))
  rows=idx[ii];cc=cols[kk]
  sup=np.asarray(list(combinations(range(s),m+1)))
  V=P[rows[:,None,None],sup[None,:,:],cc[:,0,None,None]]
  pos,sub=np.nonzero((V.min(2)<-tol)&(V.max(2)>tol))
  if not len(pos):continue
  r=rows[pos];cols=cc[pos];v=sup[sub]
  A=P[r[:,None,None],v[:,None,:],cols[:,:,None]]
  valid=(A.min(2)<-tol).all(1)&(A.max(2)>tol).all(1)
  if not np.any(valid):continue
  r=r[valid];A=A[valid];v=v[valid]
  A/=abs(A).max(2,keepdims=True)
  if m==1:
   q=A[:,0,1]/(A[:,0,1]-A[:,0,0])
   w=np.stack([q,1.-q],1)
  else:
   lhs=np.concatenate([A,np.ones((len(r),1,m+1))],axis=1)
   ok=abs(np.linalg.det(lhs))>1.e-12
   r=r[ok];lhs=lhs[ok];v=v[ok]
   if not len(r):continue
   y=np.zeros((len(r),m+1,1));y[:,-1]=1.
   w=np.linalg.solve(lhs,y)[:,:,0]
   good=(w.min(1)>=-1.e-10)&(w.max(1)<=1.+1.e-10)
   w=np.clip(w[good],0.,1.);w/=w.sum(1,keepdims=True)
   r=r[good];v=v[good]
  if len(r):
   weights=np.zeros((len(r),s));weights[np.arange(len(r))[:,None],v]=w
   yield r,weights
def minimize(P,Q):
 """Min of f(P) and f(P)-f(Q) for a common mixture.
 f is the sum of positive parts. On a sign cell of P, f(P) is affine
 and -f(Q) is concave, hence both minima occur at vertices of P cells.
 Independent supporting planes at the original vertices provide lower bounds.
 """
 f=positive(P);g=positive(Q)
 mi=f.min(1);di=(f-g).min(1)
 t0=(P>0.)*1.0
 dots=t0@P.transpose(0,2,1)
 lower=dots.min(2).max(1)
 lower_delta=(dots-g[:,None,:]).min(2).max(1)
 wi=np.eye(P.shape[1])[f.argmin(1)]
 wd=np.eye(P.shape[1])[(f-g).argmin(1)]
 count=0
 for r,W in candidates(P):
  count+=len(r)
  a=positive(np.einsum('ij,ijk->ik',W,P[r]))
  b=positive(np.einsum('ij,ijk->ik',W,Q[r]))
  for u,v,best in [(a,mi,wi),(a-b,di,wd)]:
   before=u<v[r];np.minimum.at(v,r,u)
   take=before & (u==v[r]);best[r[take]]=W[take]
 assert min((di-lower_delta).min(),(mi-lower).min())>=-1.e-6
 for w in [wi,wd]:assert w.min()>=0 and np.max(abs(w.sum(1)-1))<1.e-10
 def mix(P,w):return positive(np.einsum('ij,ijk->ik',w,P))
 assert np.max(abs(mix(P,wi)-mi))<1.e-6
 assert np.max(abs(mix(P,wd)-mix(Q,wd)-di))<1.e-6
 return dict(best=mi,common=di,max=f.max(1),lower=lower,common_bound=lower_delta,w_best=wi,w_min=wd,candidates=count)
def lp(P,Q):
 """Independent LP check. f(Q) is a maximum over binary sign masks.
 Enumerate only the variable signs. Minimize the difference to each
 linear form by an epigraph formulation for f(P).
 """
 scale=max(abs(P).max(),abs(Q).max(),1.)
 P=P/scale;Q=Q/scale
 s,k=P.shape
 vary=(Q.min(0)<0)&(Q.max(0)>0)
 fixed=(Q.min(0)>=0).astype(float)
 co=np.column_stack([P.T,-np.eye(k)])
 out=[]
 for seq in product([0.,1.],repeat=int(vary.sum())):
  form=fixed.copy();form[vary]=seq
  res=linprog(np.r_[-Q@form,np.ones(k)],A_ub=co,b_ub=np.zeros(k),A_eq=[np.r_[np.ones(s),np.zeros(k)]],b_eq=[1.],bounds=(0.,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  assert res.success,res.message
  out.append(res.fun)
 return min(out)*scale
def selftest():
 rng=np.random.default_rng(3184123)
 P=rng.normal(size=(12,5,8));Q=rng.normal(size=(12,5,8))
 P[0,:,:]=0.;P[0,:,:5]=np.eye(5)-.2;Q[0]=0.
 P[1,0]=P[1,4];P[2,:,0]=P[2,:,1];P[3,:,0]=0.
 tests=[]
 for i in range(12):
  if i>0:Q[i,:,3:]=abs(Q[i,:,3:])
  e=minimize(P[i:i+1],Q[i:i+1]);a=e['common'][0];b=lp(P[i],Q[i])
  np.testing.assert_allclose(a,b,atol=1.e-7)
  assert envelope(P[i:i+1],Q[i:i+1])[0]<=b+1.e-6
  if i==0:assert abs(a)<1.e-10 and np.max(abs(e['w_min']-.2))<1.e-10
  tests.append(dict(sample='synthetic',row=i,cell=a,lp=b,error=abs(a-b)))
 return tests
def body(b,p,n,pat,amp,ph,low):
 key='short' if low else 'ligament'
 a,th,tau,rates,_,_=articulated(b,key,'native',p,n,amp,ph,pat)
 for foot,shift in [('l',0.),('r',.5)]:
  a[foot]['stance']=np.abs((a['u']+shift+.5)%1-.5)<.5*p['duty']-1.e-9
 a['slack']=support(a['l'],a['r'],a['zmp'],p)
 assert a['slack'].min()>=-1.e-8 and a['F'][:,2].min()>0
 mu=[];e=[];mom=[];power=[];deficit=[]
 for split in SPLITS:
  inv,fd,_=inverse(key,'native',n,p,b,system=a,split=split)
  P=np.column_stack([fd[f'{side}_{joint}_power_W']for side in ['L','R']for joint in ['mtp','ankle','knee','hip']])
  assert abs(positive(P).sum()*a['dt']-inv['joint_positive_J'])<1.e-6
  mu.append(inv['max_mu']);e.append(inv['max_Ferror_N']);mom.append(inv['max_Merror_Nm'])
  c=corner_forces(a['l'],a['r'],a['zmp'],a['F'],a['yaw'],p,split)
  deficit.append(max(0.,(norm(c['friction'])-.65*c['normal']).max()))
  power.append(P)
 assert max(mu)<.65 and max(e)<1.e-5 and max(mom)<1.e-5 and max(deficit)<1.e-5
 A=[]
 for path_low in (True,False):
  memo={(path_low,'native',pat,amp,ph,n):(th,tau,rates,0.,a['dt'],a['slack'].min())}
  # Deliberately pass the same body kinematics and inverse torques for either path.
  res=analyze(b,p,'native',pat,amp,ph,n,path_low,'volume','compatible',.03,1,memo)
  A.append(res['axial_J'])
 return np.stack(power,1),np.array(A),max(mu),max(e),max(mom),max(deficit)

def job(case):
 pat,amp,ph,n,trace=case
 b,p=setup();dt=p['period']/n
 L,l,mu,err,me,ce=body(b,p,n,pat,amp,ph,True)
 H,h,m2,e2,b2,c2=body(b,p,n,pat,amp,ph,False)
 both=minimize(H,L);back=minimize(L,H)
 LL=positive(L).sum(0)*dt
 HH=positive(H).sum(0)*dt
 def total(q):return q.sum()*dt
 axial=h[1]-l[0]
 gain_L=l[1]-l[0];gain_H=h[1]-h[0]
 pair=HH-LL+axial
 common=total(both['common'])+axial
 independent=total(both['best']-back['max'])+axial
 opt=total(both['best']-back['best'])+axial
 dual=envelope(H,L)
 assert np.max(dual-both['common'])<1e-5
 bound=total(np.maximum(dual,both['common_bound']))+axial
 ibound=total(both['lower']-back['max'])+axial
 obound=total(both['lower']-back['best'])+axial
 assert ibound<=independent+1e-6 and independent<=min(common,opt)+1e-6 and common<=pair.min()+1e-6
 sd=dict(pattern=pat,amp=amp,phase=ph,n=n,
  reference_J=pair[0],five_min_J=pair.min(),five_max_J=pair.max(),
  common_min_J=common,common_max_J=-total(back['common'])+axial,common_lower_bound_J=bound,
  independent_min_J=independent,independent_max_J=total(both['max']-back['best'])+axial,
  independent_lower_bound_J=ibound,both_best_J=opt,both_best_lower_bound_J=obound,
  vertex_each_time_min_J=total((positive(H)-positive(L)).min(1))+axial,
  min_high_leg_J=total(both['best']),min_low_leg_J=total(back['best']),
  low_body_low_route_J=l[0],low_body_high_route_J=l[1],high_body_low_route_J=h[0],high_body_high_route_J=h[1],
  route_low_body_J=gain_L,route_high_body_J=gain_H,interaction_J=gain_H-gain_L,
  mass_low_route_J=HH[0]-LL[0]+h[0]-l[0],mass_high_route_J=HH[0]-LL[0]+h[1]-l[1],
  max_mu=max(mu,m2),max_residual_N=max(err,e2),max_residual_Nm=max(me,b2),max_cone_excess_N=max(ce,c2),extra_vertices=both['candidates']+back['candidates'])
 tests=[]
 if trace:
  ix=np.unique([np.argmax(both['common']-both['common_bound']),np.argmax((positive(H)-positive(L)).min(1)-both['common']),np.argmax(positive(L).max(1)-positive(L).min(1)),int(n*.225)])
  for i in ix:
   for s,U,V,f in [('common',H,L,both['common']),('highmin',H,np.zeros_like(L),both['best']),('lowmin',L,np.zeros_like(H),back['best'])]:
    a=f[i];b1=lp(U[i],V[i])
    tests.append(dict(sample=f'{pat}-{amp}-{ph}-{n}-{s}',row=int(i),cell=a,lp=b1,error=abs(a-b1)))
  if trace==2:
   extra=dict(u=np.arange(n)/n,min_common_W=both['common'],max_common_W=-back['common'],min_L_W=back['best'],min_H_W=both['best'],reference_W=positive(H[:,0])-positive(L[:,0]))
   for i,rule in enumerate(SPLITS):extra['min_share_'+rule]=both['w_min'][:,i]
   csvout(pd.DataFrame(extra),RES/'force_mixture_trace.csv')
 return sd,tests
def main():
 lock();tests=selftest()
 rt=pd.read_csv(RES/'work_resolved.csv')
 fs=rt.query("match=='native' and n==4800 and split=='nearest' and feasible")
 assert len(fs)==47
 cases=[]
 for j,r in enumerate(fs.itertuples()):
  for n in (2400,4800,9600):
   flag=2 if j==0 and n==4800 else int(j%8==0 and n==4800)
   cases.append((r.pattern,r.amp,r.phase,n,flag))
 out=[]
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  for sd,t in pool.map(job,cases):
   out.append(sd);tests+=t
   if len(out)%24==0:print(len(out),'solved',flush=True)
 a=pd.DataFrame(out);t=pd.DataFrame(tests)
 assert t.error.max()<1.e-3
 d=a.query('n==4800').copy()
 z=fs.merge(d,on=['pattern','amp','phase','n'],validate='one_to_one')
 assert len(z)==47 and abs(z.reference_J-z.delta_total_J).max()<1.e-5
 csvout(a,RES/'force_mixtures.csv');csvout(t,RES/'force_mixture_lp.csv')
 metrics='reference_J common_min_J common_lower_bound_J common_max_J independent_min_J independent_max_J both_best_J both_best_lower_bound_J route_low_body_J route_high_body_J mass_low_route_J mass_high_route_J interaction_J'.split()
 v=d[metrics].agg(['min','median','max']).T
 v['negative']=(d[metrics]<0).sum()
 v['max_change_J']=np.max(abs(a.query('n==9600')[metrics].to_numpy()-d[metrics].to_numpy()),axis=0)
 csvout(v.rename_axis('item').reset_index(),RES/'force_mixture_range.csv')
 print(v.round(5))
 score=dict(W1=bool(d.common_lower_bound_J.min()>0),W2=bool(d.independent_min_J.min()<=0),W3=bool(d.both_best_lower_bound_J.min()>0),
  W4=bool(max(d.route_low_body_J.max(),d.route_high_body_J.max())<0),W5=bool((d.mass_low_route_J>-d.route_high_body_J).all()),
  trace={'n':4800,'pattern':str(fs.iloc[0].pattern),'amp':float(fs.iloc[0].amp),'phase':float(fs.iloc[0].phase)},max_lp_error_W=t.error.max())
 save_json(RES/'force_mixture_score.json',score);print(score)
if __name__=='__main__':main()

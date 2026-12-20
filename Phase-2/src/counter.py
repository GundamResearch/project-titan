"""Adversarial tests selected after looking at the broad samples. No proof of extrema."""
from sweep import *
from scipy.optimize import differential_evolution
def alternate():
 rng=pd.read_csv(R/'data/factors.csv')
 lo=rng.lower.to_numpy();hi=rng.upper.to_numpy()
 islog=rng['transform'].eq('log').to_numpy()
 def evaluate(v):
  x=lo[:,None]+(hi-lo)[:,None]*v
  x[islog]=lo[islog,None]*np.exp(np.log(hi[islog,None]/lo[islog,None])*v[islog])
  return x
 return evaluate
def contest(j,seed,opt):
 fn=alternate();g=geometry(j)
 def goal(U):
  x=fn(np.atleast_2d(U.T).T)
  y=portable(x,g)
  a,b=y[0],y[4]
  d=a-b
  if opt=='increase':p=d
  if opt=='decrease':p=-d
  if opt=='flip':p=np.minimum(a-1,1-b)
  if opt=='reverse':p=np.minimum(1-a,b-1)
  if opt=='limited':p=d-10*np.maximum(0.,y[5]-1.)-10*np.maximum(0.,y[6]-3.49)
  return -p if U.ndim==2 else -p[0]
 res=differential_evolution(goal,[(0.,1.)]*16,vectorized=True,updating='deferred',popsize=12,init='sobol',rng=np.random.default_rng(seed),maxiter=170,polish=True,tol=1e-8)
 x=fn(res.x[:,None])
 y=portable(x,g)[:,0]
 ref=full_reference(x.ravel(),j)
 assert np.allclose(y,ref,rtol=1.e-8,atol=1.e-11)
 return dict(geometry=j,seed=seed,objective=opt,score=-res.fun,iter=res.nit,stopped_by_tolerance=bool(res.success),delta=ref[0]-ref[4],error=abs(y-ref).max(),**dict(zip(factors().name,x.ravel())),**{'out_'+k:v for k,v in zip(PLUS,ref)})
def worker(args):return contest(*args)
def optimize():
 plans=list(product(GEOS,[4313,8271],['increase','decrease','flip','reverse','limited']))
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(int(os.getenv("TITAN_WORKERS","6")))as ex:
  r=list(ex.map(worker,plans))
 p=pd.DataFrame(r);save(p,'extremes')
 print(p.groupby(['geometry','objective']).score.max().unstack().round(5),flush=True)
def replay():
 rows=[]
 for i in getseeds():
  x,_=points(i,16)
  for j in GEOS:
   a=portable(x,geometry(j))
   for k in np.where((a[0]>1.)!=(a[4]>1.))[0]:
    v=x[:,k]
    ref=full_reference(v,j)
    rows.append(dict(geometry=j,seed=i,idx=k,gain=a[0,k],soft=a[4,k],direct=ref[0],direct_soft=ref[4],delta=ref[0]-ref[4],cross=(ref[0]>1)!=(ref[4]>1),**dict(zip(factors().name,v))))
 v=pd.DataFrame(rows);save(v,'flips')
 tab=pd.read_csv(O/'sweep_counts.csv')
 assert len(v)==tab.fused_flips.sum() and v.cross.all()
 print('smallest margin',min(abs(v.direct-1).min(),abs(v.direct_soft-1).min()))
def getseeds():return [31811+i*3001 for i in range(4)]
def subregions():
 # Re-use common ranks. Each change is specified in the released table.
 r=[];rng=factors()
 bands={'narrow_EA':{2:(270000.,1080000.)},'soft_EA':{2:(100.,10000.)},'near_template':{0:(.95,1.),1:(.9,1.),2:(270000.,1080000.),3:(.5,2.),4:(.5,2.),5:(5.e4,2.e6),6:(1.e5,1.e8),7:(.5,2.),9:(-.03,.03),10:(-.1,.1),11:(0.,.15),15:(.9,1.)}}
 for band,settings in bands.items():
  for f in rng.itertuples():
   lo,hi=settings.get(f.id,(f.lower,f.upper))
   r.append(dict(band=band,id=f.id,factor=f.name,lower=lo,upper=hi,transform=f.transform))
 save(pd.DataFrame(r),'other_bounds')
 out=[]
 for seed in getseeds():
  u=qmc.Sobol(32,scramble=True,seed=seed).random_base2(14).T
  for key,par in bands.items():
   samples=[]
   for v in [u[:16],u[16:]]:
    a=transform(v)
    for k,(l,h) in par.items():
     a[k]=l*np.exp(np.log(h/l)*v[k]) if rng.iloc[k]['transform']=='log' else l+(h-l)*v[k]
    samples.append(a)
   a,b=samples
   for j in [0,22]:
    g=geometry(j);A=estimands(portable(a,g));B=estimands(portable(b,g))
    var=np.hstack([A,B]).var(axis=1,ddof=1)
    for k,name in enumerate(rng.name):
     x=a.copy();x[k]=b[k]
     v=estimands(portable(x,g))
     total=((A-v)**2).mean(axis=1)/(2*var)
     for t,m in zip(total,NAMES):
      out.append(dict(band=key,seed=seed,geometry=j,metric=m,factor=name,total=t))
 z=pd.DataFrame(out);save(z,'sensitivity_ranges')
 print(z.query("geometry==0 and metric=='log_gain' and factor in ['EA','kd','inside','end','Ct']").groupby(['band','factor']).total.mean().unstack().round(4))
if __name__=='__main__':
 optimize();replay();subregions()

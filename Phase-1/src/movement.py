"""Finite-menu search of nearby walking trajectories. Conditions K1–K4.
Every candidate is evaluated for both bodies before selecting within and across
common admission sets. Scores compare equal speed and distance within each pair.
"""
from parity import *
from scipy.stats import qmc
from functools import lru_cache
from itertools import product
SPEEDS=(1.80,2.05,2.30)
SEEDS=(61841597,19381417)
EXPO=11
KEYS=['sample','speed','seed','pattern','amp','phase']
METRICS=['hipheight','pad_x','bob','lift','side_a','fore_a','pitch','roll','yaw','duty','period']
def library(seed,e=EXPO):
 _,base=setup()
 sample=qmc.Sobol(d=13,scramble=True,seed=seed).random_base2(e)
 for i,(kind,ph,amps,u,lift,h,x,z,r,y,p,f,s) in enumerate(sample):
  d={k:base[k] for k in METRICS}
  d.update(hipheight=base['hipheight']+.16*(h-.5),lift=.12+.12*lift,pad_x=base['pad_x']+.16*(x-.5),
   bob=.018+.038*z,side_a=base['side_a']+.010*(s-.5),fore_a=base['fore_a']+.004*(f-.5),
   pitch=base['pitch']+.8*(p-.5),roll=base['roll']+.50*(r-.5),yaw=base['yaw']+.24*(y-.5),
   duty=(.60,.62,.64)[int(3*u)])
  for speed in SPEEDS:
   yield dict(d,speed=speed,period=2.706/speed,seed=seed,sample=i,
     pattern=('smooth','neck','compensated','alternating')[int(4*kind)],amp=.4+3.6*amps,phase=360.*ph)

def trial(c,n,policy='nearest'):
 b,p=setup()
 p=p|{k:c[k] for k in METRICS+['speed']}
 meta=c|dict(n=n,split=policy)
 for key,side in [('short','low'),('ligament','high')]:
  a,theta,tau,rates,_,_=articulated(b,key,'native',p,n,c['amp'],c['phase'],c['pattern'])
  for foot,shift in [('l',0.),('r',.5)]:
   a[foot]['stance']=np.abs((a['u']+shift+.5)%1-.5)<.5*p['duty']-1.e-9
  a['slack']=support(a['l'],a['r'],a['zmp'],p)
  mar=a['slack'].min();Fmin=a['F'][:,2].min()
  dat=dict(margin_m=mar,reach_m=a['minreach'],min_normal_N=Fmin,admit=False,raw_ok=False)
  if mar>=-1.e-8 and a['minreach']>=0 and Fmin>0:
   z=corner_forces(a['l'],a['r'],a['zmp'],a['F'],a['yaw'],p,policy)
   mu=z['mu'].max()
   ok=mu<=.65 and z['minimum'].min()>-1.e-8
   guard=mar>=.005 and mu<=.60 and a['minreach']>=.020
   dat.update(mu=mu,raw_ok=ok,admit=guard and ok)
   if ok:
    inv,fd,_=inverse(key,'native',n,p,b,system=a,split=policy)
    assert inv['max_Ferror_N']<1.e-5 and inv['max_Merror_Nm']<1.e-5
    ps=passive(b,theta,key=='short')
    act=(tau+ps)*rates
    dt=a['dt']
    leg=inv['joint_positive_J'];ax=np.maximum(act,0).sum()*dt
    whole_power=fd['power_W']+(tau*rates).sum(axis=1)
    passive_power=(-ps*rates).sum(1)
    balance=norm(whole_power-fd['dEdt_W'])/norm(fd['dEdt_W'])
    dat.update(limb_J=leg,axial_J=ax,total_J=ax+leg,passive_net_J=passive_power.sum()*dt,balance=balance)
  meta.update({side+'_'+k:v for k,v in dat.items()})
 meta['common']=meta['low_admit'] and meta['high_admit']
 if meta['common']:meta['paired_J']=meta['high_total_J']-meta['low_total_J']
 return meta

def pilot():
 t=time.perf_counter()
 v=[trial(r,400) for r in library(10739,6)]
 df=pd.DataFrame(v)
 print(df.groupby('speed')[['low_admit','high_admit','common']].sum())
 print('time',time.perf_counter()-t)

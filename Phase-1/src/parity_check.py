"""Reassemble intermediate bodies and recover leg powers by virtual velocity.
Also test a different rule which allocates contact afresh at each mass.
"""
from parity import *
def jacobian(a,xy):
 xyz=np.concatenate([xy,np.zeros((*xy.shape[:2],1))],axis=2)
 # Kinematics map one unit joint coordinate rate to the velocity of each pad corner.
 jac=np.zeros((len(xy),8,8,3))
 for o,(suf,leg) in enumerate([('_L','l'),('','r')]):
  sl=slice(4*o,4*o+4)
  for j,(point,name,prox) in enumerate([('mtp','PD','MT'),('ankle','MT','Shank'),('knee','Shank','Thigh'),('hip','Thigh','HAT')]):
   c=a[leg][point]
   spin=a['segments'][name+suf]['omega']-a['segments'][prox+(suf if j<3 else '')]['omega']
   jac[:,4*o+j,sl]=np.cross(spin[:,None,:],xyz[:,sl]-c[:,None,:])
 return jac

def audit(case):
 pat,amp,ph,n,early,tref,late,extreme=case
 b,p=setup();dt=p['period']/n
 L,H,low,up0,up1,Ph=pair_fields(b,p,pat,amp,ph,n)
 m=H['m']-L['m']
 U=L['leg'];V=H['leg']
 a=L['raw'];J=jacobian(a,L['xy'])
 def ground(G):return np.einsum('njkc,nkc->nj',J,G,optimize=True)
 leg=U[:,0]+ground(L['G'][:,0])
 def energy(x):return dt*np.maximum(x,0).sum()
 low_work=energy(U[:,0])+energy(low)
 check=[]
 for s in range(len(SPLITS)):
  for bdy in (L,H):
   err=leg-ground(bdy['G'][:,s])-bdy['leg'][:,s]
   check.append(abs(err).max())
 assert max(check)<1e-7
 out=[]
 # An alternative local allocation re-evaluates ZMP and the yaw couple at every mass.
 def fresh(t,details=False):
  F=L['force']+t*(H['force']-L['force'])
  M=L['moment']+t*(H['moment']-L['moment'])
  z=np.c_[-M[:,1],M[:,0]]/F[:,2,None]
  yaw=M[:,2]-z[:,0]*F[:,1]+z[:,1]*F[:,0]
  c=corner_forces(a['l'],a['r'],z,F,yaw,p)
  G=np.concatenate([c['friction'],c['normal'][:,:,None]],-1)
  budget=energy(leg-ground(G))+energy(up0+t*(up1-up0))-low_work
  if details:return budget,c['mu'].max(),c['minimum'].min()
  return budget
 grid=np.linspace(0.,1.,17)
 u=np.array([fresh(t,True)for t in grid])
 assert u[:,1].max()<=.65 and u[:,2].min()>=-1.e-7
 count=int(np.count_nonzero(np.diff(np.signbit(u[:,0]))))
 tf=brentq(fresh,0.,1.,xtol=5e-11,rtol=1e-11)
 assert fresh(tf,True)[1]<=.65 and abs(fresh(tf))<1.e-5
 # Rebuild the full articulated body instead of interpolating endpoint torques.
 jobs=[('reference',tref),('fresh',tf)]
 if extreme:jobs+=[('first',early),('last',late)]
 for policy,t in jobs:
  key='_M_audit'
  PROFILES[key]=geometry_mix(b,t)
  mid=assemble(b,p,pat,amp,ph,n,key,False)
  del PROFILES[key]
  assert mid is not None
  P=U+t*(V-U)
  if policy=='first':w=minimize(U,P)['w_min']
  elif policy=='last':w=minimize(P,U)['w_min']
  else:
   w=np.zeros((n,5));w[:,0]=1.
  blend=lambda arr:np.einsum('ni,ni...->n...',w,arr,optimize=True)
  G=blend(L['G']+t*(H['G']-L['G'])) if policy!='fresh' else mid['G'][:,0]
  xyz=np.concatenate([L['xy'],np.zeros((*L['xy'].shape[:2],1))],axis=2)
  t1=G.sum(axis=1)-mid['force']
  t2=np.cross(xyz,G).sum(axis=1)-mid['moment']
  tp=mid['tau']-(L['tau']+t*(H['tau']-L['tau']))
  cone=max(0.,(norm(G[:,:,:2])-.65*G[:,:,2]).max())
  hi=energy(leg-ground(G))+energy((mid['tau']+Ph)*mid['dq'])
  lo=energy(leg-ground(blend(L['G'])))+energy(low)
  assert abs(mid['m']-L['m']-t*m)<1e-7
  out.append(dict(pattern=pat,amp=amp,phase=ph,n=n,rule=policy,added_kg=m*t,
          crossing_samples=count,minimum_increment_J=np.diff(u[:,0]).min(),grid_max_mu=u[:,1].max(),
          work_error_J=hi-lo,corner_force_error_N=norm(t1).max(),corner_moment_error_Nm=norm(t2).max(),
          cone_excess_N=cone,axial_error_Nm=abs(tp).max(),virtual_power_error_W=max(check),
          fresh_shift_kg=m*(tf-tref)))
 return out

def main():
 checkpoint()
 df=pd.read_csv(RES/'work_parity.csv')
 cases=[]
 for n,g in df.groupby('n',sort=False):
  take=set(g.groupby('pattern').head(1).index.tolist())
  for i,r in g.iterrows():
   if n==4800 or i in take:
    cases.append((r.pattern,r.amp,r.phase,n,r.first_kg/r.marginal_kg,r.reference_kg/r.marginal_kg,r.last_kg/r.marginal_kg,i in take))
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  out=[z for rows in pool.map(audit,cases)for z in rows]
 a=pd.DataFrame(out)
 csvout(a,RES/'work_parity_audit.csv')
 print(a[['work_error_J','corner_force_error_N','corner_moment_error_Nm','cone_excess_N','axial_error_Nm','virtual_power_error_W','fresh_shift_kg']].abs().max())
 print(a.groupby(['n','rule']).added_kg.agg(['count','min','median','max']))
 print('smallest grid increment J',min(a.minimum_increment_J))
 assert a.work_error_J.abs().max()<.02 and a.corner_force_error_N.max()<.02 and a.corner_moment_error_Nm.max()<.02 and a.axial_error_Nm.max()<.02
 assert a.cone_excess_N.max()<.0001
if __name__=='__main__':main()
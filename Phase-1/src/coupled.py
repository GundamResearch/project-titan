"""Thirty rigid bodies (pelvic remainder, 21 axial loads, 8 limb segments).
Frozen gait applied to a family of small axial bends. Passive elastic energy
and active work counted once. Rejected contacts never enter the feasible comparison.
"""
from gait import *
from mechanics import *
from jointwork import inverse
from network import net
from scipy.optimize import nnls
from itertools import product
def pitch_wave(g,u,amp,phase,pattern='smooth',harmonic=2):
 # Amplitude is the sum of absolute local peak angles in degrees, not per-joint angle.
 if pattern=='smooth':weights=np.sin(np.pi*np.arange(1,22)/22.)
 elif pattern=='neck':weights=np.r_[np.zeros(13),np.sin(np.pi*np.arange(1,9)/9.)]
 elif pattern=='alternating':weights=np.sin(21*np.pi*np.arange(1,22)/22.)
 elif pattern=='compensated':weights=np.r_[np.sin(np.pi*np.arange(1,14)/14.),-np.sin(np.pi*np.arange(1,9)/9.)*14/9]
 else:raise ValueError(pattern)
 weights/=abs(weights).sum()
 return np.radians(amp)*np.sin(2*np.pi*harmonic*u[:,None]+np.radians(phase))*weights
def lengths(g,line,theta):
 a=line['tips'][:-1]-g['joints'];r=line['tips'][1:]-g['joints']
 c=np.cos(theta);s=np.sin(theta);X=c*r[:,0]+s*r[:,2];Z=-s*r[:,0]+c*r[:,2]
 dx=X-a[:,0];dz=Z-a[:,2]
 L=np.hypot(dx,dz)
 r=(Z*dx-X*dz)/L
 return L,r
def elastic(g,key,theta,mat='prism',pretension=1.,area_multiplier=1.,pforce=None):
 p=passives(g,key,DEFAULT)
 if not p['EA'].any() or area_multiplier==0:
  return np.zeros_like(theta),np.zeros(theta.shape[0]),np.zeros_like(theta),0.
 K=p['EA']*area_multiplier
 coupling=net(g,route=p,EA=K,region='all',model=mat)
 L,arms=lengths(g,p,theta)
 S=coupling['S']
 bias=K*DEFAULT['prestrain']*pretension
 rhs=L-p['length']+S@bias
 T=np.linalg.solve(S,rhs.T).T
 for i in np.flatnonzero(T.min(1)<-1.e-8):
  A=np.linalg.cholesky(S)
  T[i]=nnls(A.T,np.linalg.solve(A,rhs[i]),maxiter=200)[0]
 R=T@S-rhs
 assert R.min()>-1.e-7 and np.max(abs(T*R))<1.e-4 and T.min()>-1.e-7
 stored=.5*np.sum(T*(T@S),axis=1)
 return -arms*T,stored,T,np.mean(T<1.e-8)
def articulated(b,key,mt,p,n,amp,phase,pattern,harmonic=2):
 a=simulate(key,mt,n,p,b,True)
 Gt=a['A'];t=a['xyz'];d=a['d'];h=a['q']-a['limbscale']*sum(limbs().values())-d[0]
 segments=a['segments']
 segments['HAT']=segment('HAT',h,t+Gt@(h[1:,0]/h[0,0]),Gt,a['dt'],p['speed'])
 positions=[];axes=[];rates=[]
 theta=pitch_wave(b,a['u'],amp,phase,pattern,harmonic)
 for i,pivot in enumerate(b['joints']):
  Q=d[i]-d[i+1] if i<20 else d[i]
  positions.append(t+Gt@pivot);axes.append(Gt[:,:,1])
  R=Rotation.from_euler('y',theta[:,i:i+1]).as_matrix()
  prev=Gt;Gt=Gt@R;t=t+(prev-Gt)@pivot
  seg=segment('j'+str(i),Q,t+Gt@(Q[1:,0]/Q[0,0]),Gt,a['dt'],p['speed'])
  parent=segments['HAT'] if i==0 else segments['j'+str(i-1)]
  rates.append(np.einsum('ij,ij->i',prev[:,:,1],seg['omega']-parent['omega']))
  segments['j'+str(i)]=seg
 total=lambda s:sum(v[s]for v in segments.values())
 F=total('F');M=total('M')
 zmp=np.stack([-M[:,1],M[:,0]],axis=1)/F[:,2:3]
 yaw=M[:,2]-np.cross(np.column_stack([zmp,np.zeros(n)]),F)[:,2]
 slack=support(a['l'],a['r'],zmp,p)
 a.update(F=F,M=M,zmp=zmp,yaw=yaw,slack=slack,E=total('E'),CoM=total('mc')/a['m'])
 c=corner_forces(a['l'],a['r'],zmp,F,yaw,p)
 ok=(slack.min(1)>=-1.e-8)&(c['minimum']>=-1.e-7)&(c['mu']<=.65)&(F[:,2]>0.)
 torque=np.zeros((n,21));df=np.zeros((n,3));dm=df.copy()
 for i in reversed(range(21)):
  s=segments['j'+str(i)];df+=s['F'];dm+=s['M']
  torque[:,i]=np.einsum('ij,ij->i',axes[i],dm-np.cross(positions[i],df))
 return a,theta,torque,np.stack(rates,axis=1),c,ok
def stats(b,key,mt,p,n,amp,phase,pattern,harmonic=2,trace=False,pretension=1.):
 a,theta,tau,rates,c,ok=articulated(b,key,mt,p,n,amp,phase,pattern,harmonic)
 meta=dict(profile=key,match=mt,pattern=pattern,amplitude_deg=amp,phase_deg=phase,harmonic=harmonic,feasible=ok.all(),inside_fraction=ok.mean(),min_ZMP_slack_m=a['slack'].min(),peak_mu=float(c['mu'].max()))
 if not ok.all():return meta,None
 dt=a['dt'];inv,fields,_=inverse(key,mt,n,p,b,system=a)
 ps,energy,T,slack=elastic(b,key,theta,pretension=pretension)
 pa=(tau-ps)*rates;pw=ps*rates
 pos=lambda v:np.maximum(v,0).sum()*dt
 leg=inv['joint_positive_J'];axial=pos(pa);before=pos(tau*rates)
 eff=path(b,.70,ROUTES[key][0]);la,r=lengths(b,eff,theta)
 active=np.maximum(ps-tau,0.)/r
 resid=fields['power_W']+np.sum(tau*rates,axis=1)-fields['dEdt_W']
 err=norm(resid)/norm(fields['dEdt_W'])
 Eout=dt*np.sum(pw)
 dE=derivative(energy,dt);ee=norm(dE+pw.sum(1))/max(norm(dE),1.)
 R=dict(**meta,full_J=work(a['E']),leg_J=leg,active_axial_J=axial,unassisted_axial_J=before,axial_saved_J=before-axial,active_total_J=leg+axial,passive_cycle_integral_J=Eout,passive_range_J=np.ptp(energy),passive_error=ee,work_balance=err,peak_T_N=np.max(active),integral_force_Ns=dt*np.sum(active),slack_fraction=slack)
 if not trace:return R,None
 W=pd.DataFrame(dict(profile=key,u=a['u'],pitch_deg=np.degrees(theta.sum(1)),root_Nm=tau[:,0],T_N=active[:,0],passive_N=T[:,0],passive_stored_J=energy,passive_W=pw.sum(1),active_W=pa.sum(1),leg_W=fields['power_W'],ZMP_margin=a['slack'].min(1)))
 return R,W
def main():
 b=read_basis();p=read_json(RES/'gait_preset.json');rows=[];keep=[];traces=[]
 for key in PROFILES:
  for mt in ['native','fixed','ballast']:
   r,_=stats(b,key,mt,p,720,0.,0.,'smooth');rows.append(r)
   assert r['feasible'] and r['active_axial_J']<1.e-5
  for mode,amp,phase in product(['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.]):
   r,_=stats(b,key,'native',p,360,amp,phase,mode)
   rows.append(r)
 df=pd.DataFrame(rows);csvout(df,RES/'axial_sweep.csv')
 summary=df.query("match=='native' and amplitude_deg>0").groupby(['pattern','amplitude_deg','phase_deg']).feasible.all()
 print('feasible for all profiles',summary.groupby('pattern').sum())
 # select the first common, nonzero, smooth case at high resolution
 chosen=None
 for mode in ['smooth','neck','compensated','alternating']:
  for amp in [1.,.5,2.,4.,.25,.125]:
   for phase in [0.,90.,180.,270.]:
    tests=[stats(b,key,'native',p,1440,amp,phase,mode,trace=True)for key in PROFILES]
    if all(t[0]['feasible']for t in tests):
     chosen=(mode,amp,phase);break
   if chosen:break
  if chosen:break
 assert chosen
 for r,trace in tests:keep.append(r);traces.append(trace)
 csvout(pd.DataFrame(keep),RES/'coupled.csv');csvout(pd.concat(traces),RES/'coupled_trace.csv')
 print(pd.DataFrame(keep)[['profile','pattern','amplitude_deg','phase_deg','leg_J','active_axial_J','axial_saved_J','active_total_J','work_balance','passive_error']].round(7).to_string(index=False))
 assert max(r['work_balance']for r in keep)<1.e-4
 rows=[]
 for key,pret in product(['mixed','ligament'],[0.,.25,.5,1.,1.5,2.]):
  r,_=stats(b,key,'native',p,1440,chosen[1],chosen[2],chosen[0],pretension=pret)
  rows.append(dict(preload_factor=pret,**r))
 csvout(pd.DataFrame(rows),RES/'preload_sweep.csv')
if __name__=='__main__':main()
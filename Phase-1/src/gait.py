"""A controlled, prescribed biped gait. No inference of dinosaur gait or metabolic cost.
All tracked positions use translating coordinates. Velocities in the ground frame.
Whole-body ground wrench via Newton--Euler. ZMP screened against a stance polygon.
"""
from __future__ import annotations
import numpy as np,pandas as pd
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
from functools import lru_cache
from axis import *
from paths import *
GDEF=dict(period=1.32,speed=2.05,duty=.62,femur=1.277,shank=1.03,mt=.439,hipheight=2.28,hip_halfwidth=.265,
  foot_halfspacing=.122,foot_halfwidth=.128,heel=.105,toe=.415,footheight=.094,lift=.19,bob=.038,
  fore_a=.014,side_a=.019,pad_x=.075,pitch=.45,roll=.50,yaw=1.2,phase_pitch=0.)
def derivative(v,dt):
 return (np.roll(v,2,0)-8*np.roll(v,1,0)+8*np.roll(v,-1,0)-np.roll(v,-2,0))/(12*dt)
def norm(x):return np.linalg.norm(x,axis=-1)
def unit(x):return x/norm(x)[...,None]
def mv(m,v):return np.einsum('nij,nj->ni',m,v)
def orientation(a,b):
 z=unit(a-b);y=unit(np.cross(z,[1.,0.,0.]));x=np.cross(y,z)
 return np.stack([x,y,z],axis=-1)
def leg(p,u,hip,sign):
 s=(u+(0. if sign>0 else .5)+p['duty']/2)%1-p['duty']/2
 toe0=p['duty']/2;sw=(s-toe0)/(1-p['duty'])
 frac=np.clip(sw,0.,1.);step=frac**3*(10.-15*frac+6*frac*frac)
 x=(step-s)*p['period']*p['speed']+p['pad_x']
 m=np.column_stack([x,np.full_like(x,sign*p['foot_halfspacing']),p['footheight']+p['lift']*np.sin(np.pi*frac)**4])
 pitch=np.deg2rad(24-11*np.sin(2*np.pi*s))
 ankle=m+np.stack([-p['mt']*np.sin(pitch),np.zeros_like(x),p['mt']*np.cos(pitch)],axis=1)
 q=ankle-hip;r=norm(q)
 L1,L2=p['femur'],p['shank']
 reach=np.minimum(L1+L2-r,r-abs(L1-L2))
 ell=(L1**2+r*r-L2**2)/(2*r);a=unit(q);b=unit([1.,0.,0.]-a[:,:1]*a)
 knee=hip+ell[:,None]*a+np.sqrt(np.maximum(0.,L1*L1-ell*ell))[:,None]*b
 toe=m+np.array([p['toe'],0.,-p['footheight']])
 return dict(hip=hip,knee=knee,ankle=ankle,mtp=m,toe=toe,stance=sw<=1e-10,reach=reach)
def kinematics(n,p):
 u=np.arange(n)/n;theta=2*np.pi*u
 xyz=np.column_stack([-p['fore_a']*np.sin(2*theta),p['side_a']*np.cos(theta),p['hipheight']+p['bob']*np.cos(2*theta)])
 ang=np.column_stack([p['roll']*np.cos(theta),p['pitch']*np.sin(2*theta+np.radians(p['phase_pitch'])),p['yaw']*np.sin(theta)])
 for i in [2,4,6,8,10]:
  xyz[:,0]+=p.get(f'xc{i}',0.)*np.cos(i*theta)+p.get(f'xs{i}',0.)*np.sin(i*theta)
 for i in [1,3,5]:
  xyz[:,1]+=p.get(f'yc{i}',0.)*np.cos(i*theta)+p.get(f'ys{i}',0.)*np.sin(i*theta)
  ang[:,2]+=p.get(f'zc{i}',0.)*np.cos(i*theta)+p.get(f'zs{i}',0.)*np.sin(i*theta)
 R=Rotation.from_euler('xyz',ang,degrees=True).as_matrix()
 L=leg(p,u,xyz+R[:,:,1]*p['hip_halfwidth'],1)
 H=leg(p,u,xyz-R[:,:,1]*p['hip_halfwidth'],-1)
 return u,xyz,R,L,H
@lru_cache(None)
def limbs():
 parts,_=build('sail')
 return {p.name:p.Q for p in parts if p.group in ['Thigh','Shank','MT','PD']}
def kinematic_bodies(q,limbscale,xyz,A,l,r):
 legs=limbs()
 core=q-limbscale*sum(legs.values())
 yield 'HAT',core,xyz+(A@(core[0,1:]/core[0,0])),A
 for suf,s in [('_L',l),('',r)]:
  for key,prox,dist,f in [('Thigh','hip','knee',.46),('Shank','knee','ankle',.50),('MT','ankle','mtp',.52),('PD','mtp','toe',.39)]:
   Q=legs[key+suf]*limbscale
   a=s[prox];b=s[dist]
   R=orientation(a,b)
   yield key+suf,Q,a+f*(b-a),R
def segment(name,Q,C,R,dt,speed):
 m=Q[0,0];I=R@inert(Q)@R.transpose(0,2,1)
 V=derivative(C,dt)+[speed,0.,0.];F=m*(derivative(V,dt)+[0.,0.,G])
 a=derivative(R,dt)@R.transpose(0,2,1);a=.5*(a-a.transpose(0,2,1))
 w=np.column_stack([a[:,2,1],a[:,0,2],a[:,1,0]])
 h=mv(I,w);M=np.cross(C,F)+derivative(h,dt)
 T=.5*m*norm(V)**2+.5*(w*h).sum(1)
 E=m*G*C[:,2]+T
 return dict(F=F,M=M,E=E,T=T,m=m,mc=m*C,V=V,omega=w)
def support(left,right,zmp,p):
 """Half-spaces of the Minkowski sum: segment joining foot centers + aligned rectangular pad."""
 a=left['mtp'][:,:2].copy();b=right['mtp'][:,:2].copy()
 a[:,0]+=(p['toe']-p['heel'])/2;b[:,0]+=(p['toe']-p['heel'])/2
 A=left['stance'];B=right['stance'];assert (A|B).all()
 lo=np.where(A[:,None],a,b);hi=np.where(B[:,None],b,a)
 mid=(lo+hi)*.5;delta=(hi-lo)*.5;size=np.array([.5*(p['heel']+p['toe']),p['foot_halfwidth']])
 box=size+abs(delta)-abs(zmp-mid)
 # third normal direction in double stance
 v=np.stack([-delta[:,1],delta[:,0]],axis=1);v/=np.maximum(1.e-8,norm(v)[:,None])
 e=np.sum(abs(v)*size,axis=1)-abs(np.sum((zmp-mid)*v,axis=1))
 e[~(A&B)]=np.inf
 return np.column_stack([box,e])
def work(e):return np.maximum(0.,np.roll(e,-1,axis=0)-e).sum()
def simulate(key='short',match='native',n=480,p=None,b=None,return_raw=False):
 if p is None:p=GDEF
 if b is None:b=read_basis()
 q,d=mix(b,*PROFILES[key],match);raw=mix(b,*PROFILES[key])[0]
 limbscale=q[0,0]/raw[0,0] if match=='fixed' else 1.
 dt=p['period']/n;u,xyz,A,l,r=kinematics(n,p)
 segments={name:segment(name,Q,C,R,dt,p['speed'])for name,Q,C,R in kinematic_bodies(q,limbscale,xyz,A,l,r)}
 total=lambda s:sum(t[s]for t in segments.values())
 F=total('F');M=total('M');E=total('E');m=total('m');CoM=total('mc')/m
 assert abs(q[0,0]-m)<1.e-7
 zmp=np.stack([-M[:,1],M[:,0]],axis=1)/F[:,2:3]
 slack=support(l,r,zmp,p)
 yaw=M[:,2]-np.cross(np.column_stack([zmp,np.zeros(n)]),F)[:,2]
 friction=norm(F[:,:2])/F[:,2];minreach=min(l['reach'].min(),r['reach'].min())
 if return_raw:return locals()
 # Sampling the exact world contact coordinate after removing wrap and splitting intervals
 drift=0.;length_error=0.
 for s in [l,r]:
  w=s['mtp'][:,0]+u*p['period']*p['speed'];adj=s['stance'][1:]&s['stance'][:-1]
  drift=max(drift,np.abs(np.diff(w)[adj]).max())
  length_error=max(length_error,abs(norm(s['hip']-s['knee'])-p['femur']).max(),abs(norm(s['knee']-s['ankle'])-p['shank']).max(),abs(norm(s['ankle']-s['mtp'])-p['mt']).max())
 corner=corner_forces(l,r,zmp,F,yaw,p)
 feasible=(corner['minimum']>=-1e-7)&(corner['mu']<=.65)&(F[:,2]>0)&(slack.min(1)>=-1e-8)
 bodywork=work(E);segwork=sum(work(s['E'])for s in segments.values())
 return dict(corner_mu_max=corner['mu'].max(),min_corner_weight=corner['minimum'].min(),contact_ok=feasible.all(),contact_fraction=feasible.mean(),max_corner_force_err_N=corner['err'].max(),max_corner_moment_err_Nm=corner['momenterr'].max(),mass_kg=m,speed_m_s=p['speed'],stride_m=p['speed']*p['period'],cycle_s=p['period'],positive_J=bodywork,separate_positive_J=segwork,mechanical_COT=bodywork/(p['speed']*p['period']*m*G),separate_COT=segwork/(p['speed']*p['period']*m*G),com_x_mean=CoM[:,0].mean(),com_z_mean=CoM[:,2].mean(),min_ZMP_slack_m=slack.min(),forward_min_m=slack[:,0].min(),lateral_min_m=slack[:,1].min(),inside_fraction=np.mean(slack.min(1)>=0.),min_Fz_BW=min(F[:,2])/(m*G),max_Fz_BW=max(F[:,2])/(m*G),peak_friction_ratio=friction.max(),free_yaw_Nm_max=abs(yaw).max(),reach_slack_m=minreach,leg_error_m=length_error,foot_drift_m=drift,mean_force_error=np.linalg.norm(F.mean(0)-[0,0,m*G])/(m*G))
def fit_pilot(b,p=GDEF):
 """Only the short counterfactual tunes one nominal gait. Held identical across morphs thereafter."""
 var=['fore_a','side_a','pad_x','pitch','roll','yaw']
 x0=np.array([p[k]for k in var])
 def resid(x):
  d=simulate(n=160,p=p|dict(zip(var,x)),b=b,return_raw=True)
  slack=d['slack']
  return np.r_[np.maximum(0.,.050-slack).ravel()*3.,np.maximum(.03-d['minreach'],0.)*5,(x-x0)/[.03,.045,.13,.8,1.,2.]*.06]
 z=least_squares(resid,x0,bounds=([0.,0.,-.3,-2.,-2.,.01],[.065,.10,.35,2.,2.,3.]),max_nfev=80,ftol=1e-10)
 return p|dict(zip(var,z.x))
def corner_forces(l,r,zmp,F,yaw,p,split='nearest'):
 """Construct a sufficient point-contact wrench on the four corners of each pad.
 Compute the minimum normalized displacement split between feet subject to pad bounds,
 then use separable bilinear corner weights and a yaw couple. Feasible if all nonnegative
 weights, positive normal force and required mu <= chosen friction bound.
 """
 A=l['stance'];B=r['stance'];n=len(A)
 a=l['mtp'][:,:2].copy();b=r['mtp'][:,:2].copy()
 h=np.array([.5*(p['toe']+p['heel']),p['foot_halfwidth']]);off=.5*(p['toe']-p['heel'])
 a[:,0]+=off;b[:,0]+=off
 z=(zmp-b)/h;d=(a-b)/h
 t=(z*d).sum(1)/(d*d).sum(1)
 left=np.zeros(n);right=np.ones(n)
 for i in [0,1]:
  good=abs(d[:,i])>1.e-10
  q=z[good,i]/d[good,i];w=1./abs(d[good,i])
  left[good]=np.maximum(left[good],q-w);right[good]=np.minimum(right[good],q+w)
 t=np.where(A&B,np.maximum(np.minimum(t,right),left),A.astype(float))
 dual=A&B
 if split in ('front','back'):
  prefer=np.where((d[:,0]>0)==(split=='front'),right,left)
  t=np.where(dual,.25*t+.75*prefer,t)
 elif split=='ramp':
  u=np.arange(n)/n
  period=p['duty']-.5
  f=(u+.5*p['duty'])%1
  k=np.clip((f%.5)/period,0.,1.)
  mix_frac=k**2*(3-2*k)
  desired=np.where(f<.5,mix_frac,1.-mix_frac)
  t=np.where(dual,np.maximum(np.minimum(desired,right),left),t)
 elif split=='middle':
  t=np.where(dual,(left+right)/2.,t)
 elif split!='nearest':raise ValueError(split)
 corners=np.array([[-1.,-1.],[-1.,1.],[1.,-1.],[1.,1.]])
 rel=z-t[:,None]*d
 bary=np.prod(1.+corners[None,:,:]*rel[:,None,:],axis=2)/4
 w=np.column_stack([bary*t[:,None],bary*(1.-t[:,None])])
 points=np.concatenate([a[:,None,:]+h*corners,b[:,None,:]+h*corners],axis=1)
 delta=points-zmp[:,None,:];spin=np.sum(w*np.sum(delta**2,axis=-1),axis=1)
 e=np.stack([-delta[:,:,1],delta[:,:,0]],axis=-1)
 tang=F[:,None,:2]+e*(yaw/np.maximum(spin,1.e-8))[:,None,None]
 Ft=tang*w[:,:,None];N=w*F[:,2,None]
 mu=np.max(np.where(w>1e-9,norm(tang)/np.maximum(F[:,2,None],1.),0.),axis=1)
 err=np.max(abs(Ft.sum(1)-F[:,:2]),axis=1)
 me=np.max(abs((N[:,:,None]*delta).sum(1)),axis=1)
 ze=abs((e*Ft).sum((1,2))-yaw)
 return dict(lambda_left=t,weights=w,mu=mu,normal=N,friction=Ft,xy=points,minimum=w.min(1),err=err,momenterr=np.maximum(me,ze))
def fit(b,p=GDEF):
 # train a common waveform on low and thick only. Components in metres or degrees.
 # No work or mass ranking enters this loss.
 var=['pad_x','pitch','roll','yaw','fore_a','side_a']+[f'x{i}{k}'for i in 'cs'for k in (2,4,6,8,10) if not(i=='s'and k==2)]+['yc3','ys1','ys3','zc1','zc3','zs3','zc5','zs5']
 std=np.array([.12,1.,1.,1.25,.03,.04]+[.027/(int(s[2:])/2)**2 for s in var[6:15]]+[.005,.015,.005,1.3,.22,.22,.07,.07])
 x0=np.array([p.get(k,0.)for k in var]);x0[1]=-.65;x0[3]=-.1;x0[4]=0.
 def resid(z):
  vals=p|dict(zip(var,x0+z*std));L=[]
  for key in ['short','muscle']:
   e=simulate(key=key,n=200,p=vals,b=b,return_raw=True)
   # Screen slightly beyond nominal single-stance, guarding the transition at 0.19 cycles.
   left=e['l'].copy();right=e['r'].copy()
   for foot in (left,right):
    st=foot['stance'];foot['stance']=st & np.roll(st,1) & np.roll(st,-1)
   slack=support(left,right,e['zmp'],vals);yaw=e['yaw']/e['F'][:,2]
   L.extend([np.maximum(0.,.045-slack).ravel()*3.,yaw*.65,np.maximum(0.,abs(yaw)-.031)*6.,np.maximum(0.,e['friction']-.32)*.45,np.maximum(0.,.45-e['F'][:,2]/(e['m']*G))*.4])
  return np.concatenate([*L,z*.025])
 z=least_squares(resid,np.zeros_like(std),bounds=(-2.5,2.5),max_nfev=48,ftol=1e-6)
 return p|dict(zip(var,x0+z.x*std))
def main():
 b=read_basis();p=fit(b);print('fitted',p)
 save_json(RES/'gait_preset.json',p);r=[];pose=[];trials=[]
 for key in PROFILES:
  for mt in ['native','fixed','ballast']:
   for label,s in [('nominal',p),('gentle',p|dict(bob=.019,pitch=p['pitch']*.5,yaw=p['yaw']*.5)),('pronounced',p|dict(bob=.057,pitch=p['pitch']*1.5,yaw=p['yaw']*1.5)),('slower',p|dict(speed=1.65,period=1.50)),('faster',p|dict(speed=2.45,period=1.18))]:
    q=simulate(key,mt,720,s,b);r.append(dict(profile=key,matching=mt,trial=label,**q))
   if mt=='ballast':continue
   a=simulate(key,mt,720,p,b,True)
   trials.append(pd.DataFrame(dict(profile=key,matching=mt,u=a['u'],com_x=a['CoM'][:,0],com_y=a['CoM'][:,1],com_z=a['CoM'][:,2],zmp_x=a['zmp'][:,0],zmp_y=a['zmp'][:,1],Fx=a['F'][:,0],Fy=a['F'][:,1],Fz=a['F'][:,2],yaw=a['yaw'],margin=a['slack'].min(1),energy=a['E'],kinetic=a['total']('T'),stance_L=a['l']['stance'],stance_R=a['r']['stance'])))
   if key=='short' and mt=='native':
    D={'phase':a['u']}
    for j,n in enumerate('xyz'):
     D['hip_'+n]=a['xyz'][:,j]
     for i in range(3):D[f'R{j}{i}']=a['A'][:,j,i]
     for side,k in [('left','l'),('right','r')]:
      for limb in ['hip','knee','ankle','mtp','toe']:D[side+'_'+limb+'_'+n]=a[k][limb][:,j]
    csvout(pd.DataFrame(D),RES/'pose.csv')
 df=pd.DataFrame(r);csvout(df,RES/'gait.csv');csvout(pd.concat(trials),RES/'gait_trace.csv')
 print(df.query("trial=='nominal' and matching!='ballast'")[['profile','matching','positive_J','separate_positive_J','mechanical_COT','min_ZMP_slack_m','inside_fraction','peak_friction_ratio','reach_slack_m']].round(4).to_string(index=False))
 conv=pd.DataFrame([dict(profile=k,N=n,**simulate(k,'native',n,p,b))for k in ['short','muscle']for n in [180,360,720,1440,2880,5760,11520]])
 csvout(conv,RES/'gait_convergence.csv')
 print('drift',df.foot_drift_m.max(),'residual',df.leg_error_m.max())
if __name__=='__main__':main()
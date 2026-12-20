"""Adversarial work comparisons: matched elastic material, closure of assembly pretension,
time refinement and structural screens. Interval conclusions are conditional on paths.
"""
import numpy as np,pandas as pd
from coupled import *
from scipy.optimize import nnls
from scipy.linalg import solve
from mechanics import AP
def topology(b,low,control='volume',material='prism',end_count=1):
 p=passives(b,'ligament',DEFAULT)
 high=p.copy();A=p['area'].copy()
 if low:
  p=path(b,.85,0.)
  if control=='volume':A*=high['length']/p['length']
 EA=DEFAULT['modulus']*A
 S=net(b,route=p,EA=EA,region='all',model=material)
 C=S['C'].copy();C[[0,-1]]/=end_count
 Cmat=(S['D']*C.ravel())@S['D'].T
 S['S']=Cmat+np.diag(p['length']/EA)
 return p,EA,S,C
def analyze(b,p,mt,pattern,amp,phase,n,low_weight,ctrl='volume',preload='target',pre=.03,ends=1,cache=None):
 """Use only the two identical-area axial hardware comparisons, with a fixed pose and chosen body."""
 if cache is None:cache={}
 k=(low_weight,mt,pattern,amp,phase,n)
 if k not in cache:
  name='short' if low_weight else 'ligament'
  a,theta,tau,rates,c,ok=articulated(b,name,mt,p,n,amp,phase,pattern)
  if not ok.all():cache[k]=None
  else:
   inv,fields,_=inverse(name,mt,n,p,b,system=a)
   cache[k]=theta,tau,rates,inv['joint_positive_J'],a['dt'],a['slack'].min()
 if cache[k]is None:return None
 th,tau,rates,legs,dt,margin=cache[k]
 line,EA,sys,C=topology(b,low_weight,ctrl,end_count=ends)
 S=sys['S'];L,arm=lengths(b,line,th)
 rhs0=S@(EA*pre) if preload=='target' else pre*line['length']
 target=L-line['length']+rhs0
 T=np.linalg.solve(S,target.T).T
 for i in np.flatnonzero(T.min(1)<-1.e-8):
  R=np.linalg.cholesky(S)
  T[i]=nnls(R.T,np.linalg.solve(R,target[i]),maxiter=200)[0]
 assert T.min()>-1e-7
 delta=((T@sys['D'])*C.ravel()).reshape(n,-1,3)
 height_disp=(norm(delta)/sys['d']).max()
 energy=.5*np.sum(T*(T@S),axis=1);power=-arm*T*rates
 residual=tau+T*arm
 ah=path(b,.70,0.);la,r=lengths(b,ah,th);tension=np.maximum(-residual,0.)/r
 # Neutral direction approximation for guide load screen only. Includes the low extensor.
 f=np.zeros((n,22,3));mom=np.zeros((n,22))
 for route,fr in [(line,T),(ah,tension)]:
  v=fr[:,:,None]*route['u']
  cur=np.zeros_like(f);cur[:,:-1]+=v;cur[:,1:]-=v;f+=cur
  mom+=cur[:,:,0]*(route['h']-.34*b['h0'])
 stress=abs(mom)/(.7*.04*AP**2/6)+abs(f[:,:,2])/(.7*.04*AP)
 axial=np.maximum(residual*rates,0.).sum()*dt
 return dict(low=low_weight,leg_J=legs,axial_J=axial,total_J=legs+axial,unassisted_J=legs+np.maximum(tau*rates,0.).sum()*dt,margin=margin,peak_ligament_N=T.max(),
  interior_MPa=stress[:,1:-1].max()/1e6,pelvic_if10_MPa=stress[:,0].max()/1e7,
  peak_shortening_fraction=max(rhs0/line['length']),max_relative_tip_motion=height_disp,
  passive_range_J=np.ptp(energy),net_passive_J=power.sum()*dt,peak_ligament_strain=(T/EA).max())
def paired(b,p,mt,pattern,amp,phase,n,ctrl,preload,pre,ends,cache):
 ans=[analyze(b,p,mt,pattern,amp,phase,n,low,ctrl,preload,pre,ends,cache)for low in [True,False]]
 keys=dict(match=mt,pattern=pattern,amp=amp,phase=phase,n=n,material_rule=ctrl,pretension=preload,shortening=pre,terminals=ends)
 if None in ans:return keys|dict(feasible=False)
 a,h=ans
 return keys|dict(feasible=True,delta_J=h['total_J']-a['total_J'],high_vs_bare_short_J=h['total_J']-a['unassisted_J'],delta_leg_J=h['leg_J']-a['leg_J'],delta_axial_J=h['axial_J']-a['axial_J'],low_total_J=a['total_J'],high_total_J=h['total_J'],high_interior_MPa=h['interior_MPa'],low_interior_MPa=a['interior_MPa'],high_pelvic_10_MPa=h['pelvic_if10_MPa'],high_max_assembly_shortening=h['peak_shortening_fraction'],high_tip_motion=h['max_relative_tip_motion'],high_strain=h['peak_ligament_strain'],max_passive_imbalance_J=max(abs(a['net_passive_J']),abs(h['net_passive_J'])),margin=min(a['margin'],h['margin']))
def main():
 b=read_basis();p=read_json(RES/'gait_preset.json')
 rows=[];ref=[]
 for pattern,amp,phase in product(['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.]):
  for mt in ['native','fixed','ballast']:
   cache={}
   for pretype,ends,ctrl in [('target',1,'volume'),('compatible',1,'volume'),('compatible',10,'volume'),('compatible',10,'area')]:
    r=paired(b,p,mt,pattern,amp,phase,720,ctrl,pretype,.03,ends,cache)
    rows.append(r)
 s=pd.DataFrame(rows);csvout(s,RES/'work_competition.csv')
 print(s.query("feasible==True and match=='native'").groupby(['pretension','terminals','material_rule']).delta_J.agg(['count','min','max','median']))
 for n in [360,720,1440,2880,5760]:
  for pat,am,ph in [('alternating',4.,0.),('smooth',1.,90.)]:
   memo={}
   for m,e in [('target',1),('compatible',1),('compatible',10)]:ref.append(paired(b,p,'native',pat,am,ph,n,'volume',m,.03,e,memo))
 df=pd.DataFrame(ref);csvout(df,RES/'work_refinement.csv')
 print(df[df.n==5760][['pattern','pretension','terminals','delta_J','high_vs_bare_short_J','high_max_assembly_shortening','high_tip_motion','high_interior_MPa']].round(4).to_string(index=False))
 # dense scan of smooth and kinematically extreme perturbation
 out=[]
 for pat,am,ph in [('alternating',4.,0.),('smooth',1.,90.)]:
  cache={}
  for rest in np.linspace(0.,.08,33):out.append(paired(b,p,'native',pat,am,ph,720,'volume','compatible',rest,10,cache))
 csvout(pd.DataFrame(out),RES/'pretension_threshold.csv')
if __name__=='__main__':main()
"""Falsify virtual actuator choices by explicit volume and moment budgets.
One local horizontal-fibre population per link. A generous local-dorsal
capacity test, never a biological bound on multi-articular or tendinous systems.
"""
from mechanics import *
from itertools import product
def clip(T,k,lim,sg=1):
 if not len(T):return T
 r=sg*(T[:,:,k]-lim)>0;n=r.sum(1)
 if n.min()==3:return T
 keep=[T[n==3]]
 for m in [1,2]:
  v=T[n==m];q=r[n==m]
  if len(v)==0:continue
  idx=np.arange(len(v));j=np.argmax(q if m==1 else ~q,axis=1)
  a,b,c=[v[idx,(j+i)%3]for i in range(3)]
  def point(x):return a+(x-a)*((lim-a[:,k])/(x[:,k]-a[:,k]))[:,None]
  u,w=point(b),point(c)
  if m==1:keep.append(np.stack([a,u,w],axis=1))
  else:keep.extend([np.stack([u,b,c],axis=1),np.stack([u,c,w],axis=1)])
 return np.vstack(keep)
def above(t,z):
 """Green-Gauss flux via vertical vector field. Vertical section caps and
 basal z=z_cut have identically zero flux. Return volume and first moment about cut."""
 v=clip(t,2,z)
 if not len(v):return np.zeros(2)
 x,y=(v[:,1,:]-v[:,0,:]),(v[:,2,:]-v[:,0,:])
 a=.5*(x[:,0]*y[:,1]-x[:,1]*y[:,0]);h=v[:,:,2]-z
 return np.array([a@h.sum(1)/3.,a@(h.sum(1)**2+(h*h).sum(1))/24.])
class Space:
 def __init__(self,shells,x0,x1,z):
  self.x0=x0;self.x1=x1;self.z=z
  self.V=[(weight,clip(clip(T,0,x0),0,x1,-1))for T,weight in shells if weight>0.]
  self.hi=max(T[:,:,2].max()-z for w,T in self.V if len(T))
  self.at={}
 def section(self,h):
  if h not in self.at:self.at[h]=sum(w*above(T,self.z+h)for w,T in self.V)
  return self.at[h]
 def torque(self,lf,angle,sigma,workstrain=.25):
  # Max unit torque is sigma * min(h/lf,working_strain/angle).
  # Cap the moment kernel with a second clipping plane.
  lim=workstrain*lf/np.radians(angle) if angle else np.inf
  def above_height(h):
   a,b=self.section(h)
   integral=(b+a*h-self.section(lim)[1])if h<lim else lim*a
   return integral*sigma/lf
  return above_height
 def demand(self,o,j):
  sig=o['pars']['sigma0'];ang=o['pars']['excursion_deg']
  lf=(self.x1-self.x0)*o['pars']['fiber_ratio'];N=o['T'][j];arm=o['act']['r'][j]
  V0=N*o['lf'][j]/sig
  need=N*arm;V,H=self.section(0.)
  assert V>0 and H>0
  ceiling=self.torque(lf,ang,sig);maxT=ceiling(0.)
  if need>maxT:height=minV=np.nan
  else:
   height=brentq(lambda q:ceiling(q)-need,0.,self.hi,xtol=1.e-8)
   minV=self.section(height)[0]
  if V0>V:height0=np.nan
  else:
   thresh=brentq(lambda q:self.section(q)[0]-V0,0.,self.hi,xtol=1e-8);B=self.section(thresh)
   height0=thresh+B[1]/max(B[0],1e-16)
  return dict(x_m=.5*(self.x0+self.x1),dorsal_litres=V*1000,arm_m=arm,neutral_centroid_height_m=H/V,required_litres=V0*1000,peak_possible_centroid_m=height0,fraction_by_volume=V0/V,passes_upper_screen=bool(V0<=V and height0>=arm-1e-7),required_Nm=need,ceiling_Nm=maxT,uniform_fraction=need/maxT,top_fraction=minV/V,local_capacity_ok=bool(need<=maxT),threshold_MPa=need/maxT*sig/1.e6)
def check():
 T=trimesh.creation.box([2.,3.,4.]).triangles
 a=Space([(T,1.)],-.375,.015,-.23)
 test=np.array([.39*3.*(2+.23),.39*3.*(2+.23)**2*.5])
 err=abs(a.section(0.)-test).max()
 # Independent integration by rescaled volume on the entire sagittal span
 v=[]
 for k in ['sail','hump']:
  for p in build(k)[0]:
   if p.group not in ['Neck','Torso','Sail']:continue
   z=p.T[:,:,2].min()-.04
   d=above(p.T,z)
   v.extend([abs(d[0]*p.rho/p.Q[0,0]-1.),abs((d[1]+z*d[0])*p.rho-p.Q[3,0])/p.Q[0,0]])
 assert max(err,max(v))<1.e-9
 return dict(box_error=err,whole_error=max(v))
def main():
 save_json(RES/'packing_check.json',check())
 s={}
 for k in ['sail','hump']:
  parts=build(k)[0]
  s[k]=np.vstack([p.T for p in parts if p.group in ['Neck','Torso']])
  if k=='sail':s['ridge']=np.vstack([p.T for p in parts if p.name in ['TorsoSail','NeckSail']])
 g=read_basis();rows=[]
 for key in PROFILES:
  a,t=PROFILES[key]
  V=[(s['sail'],1.-t),(s['ridge'],a*(1.-t)),(s['hump'],t)]
  C=[Space(V,g['nodes'][i,0],g['nodes'][i+1,0],g['joints'][i,2])for i in range(21)]
  for ld,angle,fr in product(['stand','pull'],[1.,3.,6.],[.35,.55,1.]):
   o=loading(g,key,load=ld,excursion_deg=angle,fiber_ratio=fr)
   for j,c in enumerate(C):
    rows.append(dict(profile=key,load=ld,cut=j,angle=angle,fibre_ratio=fr,**c.demand(o,j)))
 d=pd.DataFrame(rows);csvout(d,RES/'space_budget.csv')
 summ=d.groupby(['profile','load','angle','fibre_ratio']).agg(max_virtual_fraction=('fraction_by_volume','max'),pass_upper_screen=('passes_upper_screen','sum'),total_cuts=('cut','size'),max_uniform_fraction=('uniform_fraction','max'),feasible_cuts=('local_capacity_ok','sum'),max_threshold_MPa=('threshold_MPa','max'),virtual_L=('required_litres','sum'),available_L=('dorsal_litres','sum')).reset_index()
 csvout(summ,RES/'space_summary.csv')
 print(summ.query('fibre_ratio==.55 and angle==3.').round(4).to_string(index=False))
if __name__=='__main__':main()
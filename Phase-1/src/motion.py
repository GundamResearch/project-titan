"""Exact one-joint finite rotation and architecture tests for active tension paths."""
import numpy as np,pandas as pd
from scipy.optimize import brentq,linprog
from scipy.spatial.transform import Rotation
from mechanics import *
from itertools import product
def length(g,line,q):
 a=line['tips'][:-1]-g['joints'];b=line['tips'][1:]-g['joints']
 v=Rotation.from_euler('y',q).apply(b)
 return np.linalg.norm(v-a,axis=1)
def design(g,load='stand',match='native',ang=3,eta=.60,lf=.55,eps=.25):
 r=[]
 for key in ['short','muscle']:
  o=loading(g,key,match,load,capture=eta if key=='muscle'else 0.,excursion_deg=ang,working_strain=eps,fiber_ratio=lf)
  a=o['act'];dx=np.diff(g['nodes'][:,0]);T=o['T']
  dh=(length(g,a,1.e-6)-length(g,a,-1.e-6))/(2.e-6)
  assert np.max(abs(dh-a['r']))<1.e-8
  dl=np.maximum(abs(length(g,a,np.radians(ang))-a['length']),abs(length(g,a,-np.radians(ang))-a['length']))
  exact=np.maximum(lf*dx,dl/eps)
  r.append(dict(profile=key,linear_kg=o['muscle_kg'].sum(),exact_kg=T@exact*1060./300000.,derivative_error=max(abs(dh-a['r'])),excursion_control_fraction=np.mean(exact>lf*dx)))
 return r
def capacity(b,load,match,eta,lf,eps):
 def f(theta):
  a,c=design(b,load,match,theta,eta,lf,eps)
  return c['exact_kg']-a['exact_kg']
 if f(0)>=0:return 0.
 if f(15)<0:return np.nan
 return brentq(f,0.,15.)
def spans(b,name,load,ang,limit,where,criterion):
 """Alternative straight paths cross 1 to limit joints.
 Cables may pass lateral to intervening posts. Upper bound on design freedom.
 """
 o=loading(b,name,'native',load)
 n=len(b['joints']);t=o['act']['tips'];D=np.diff(b['nodes'][:,0]);R=[];w=[];span=[]
 for lo in range(n):
  for hi in range(lo+1,min(n,lo+limit)+1):
   u=t[hi]-t[lo];u=u/np.linalg.norm(u)
   r=np.zeros(n);r[lo:hi]=np.cross(t[hi]-b['joints'][lo:hi],u)[:,1]
   if min(r[lo:hi])<=0:continue
   # first-order excursion for either simultaneous rotations or one joint at a time
   l=.55*D[lo:hi].sum();arm=r.sum()if where=='aligned'else r.max()
   lf=max(l,arm*np.radians(ang)/.25)
   R.append(r);w.append(1000*lf*1060/300000);span.append(hi-lo)
 if criterion=='long': # allow only long or terminal short unavoidable? skip
  return
 A=np.array(R).T;M=o['M'][:,1]*.001
 ans=linprog(w,A_eq=A,b_eq=M,bounds=(0,None),method='highs')
 assert ans.success and max(abs(A@ans.x-M))<1.e-6
 return dict(required_kg=ans.fun,force_weighted_span=np.average(span,weights=ans.x),active_paths=(ans.x>1.e-6).sum())
def main():
 b=read_basis();rows=[];cs=[]
 for load,match in product(['stand','pull'],['native','fixed']):
  for angle in np.linspace(0,12,49):
   q=design(b,load,match,angle)
   for ans in q:rows.append(dict(load=load,match=match,angle_deg=angle,**ans))
  for e,lf,eps in product([.25,.60,.85],[.35,.55,.85],[.15,.25,.35]):
   c=capacity(b,load,match,e,lf,eps)
   cs.append(dict(load=load,match=match,capture=e,lf=lf,strain=eps,break_even_deg=c))
 csvout(pd.DataFrame(rows),RES/'exact_excursion.csv');df=pd.DataFrame(cs);csvout(df,RES/'angle_thresholds.csv')
 print(df.query('capture==.6 and lf==.55 and strain==.25').to_string(index=False))
 out=[]
 for load,ang,where,n in product(['stand','pull'],[1.,3.,6.,9.],['aligned','isolated'],[1,2,3,5]):
  a,c=[spans(b,key,load,ang,n,where,'all')for key in ('short','muscle')]
  out.append(dict(load=load,angle_deg=ang,scenario=where,max_span=n,short_kg=a['required_kg'],high_kg=c['required_kg'],ratio=c['required_kg']/a['required_kg'],mean_span_short=a['force_weighted_span'],mean_span_high=c['force_weighted_span']))
 df=pd.DataFrame(out);csvout(df,RES/'multiarticular.csv')
 print(df.query("load=='stand' and angle_deg==6")[['scenario','max_span','ratio']].round(3).to_string(index=False))
if __name__=='__main__':main()
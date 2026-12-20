"""Inverse design, robustness, and counterexamples. No biological priors implied."""
import numpy as np,pandas as pd
from itertools import product
from scipy.optimize import linprog
from mechanics import *
def lp(b,name,load,match='native',limit=100.,width=.040,cap=.60,anchors=10,ang=3.,base=.34,extra_mass_cap=None,sector='all'):
 """Minimum active-equivalent mass for parallel dorsal paths.
 Static equilibrium affine in the two sets of nonnegative forces (kN).
 Constraints on guide bending + axial normal stress linearized with four sign combinations.
 Use effective parallel bases at pelvic boundary only. Skull is not an isolated dorsal spine.
 """
 o=loading(b,name,match,load,excursion_deg=ang,root_fraction=base)
 p=o['pars'];n=len(b['joints']);dx=np.diff(b['nodes'][:,0])
 passive=o['pas'];resid=o['M'][:,1]-passive['T']*passive['r']
 if resid.min()<-1e-8:
  return dict(feasible=False,reason='flexor required'),None
 low=path(b,p['fraction'],0.);high=path(b,p['fraction'],cap)
 arms=np.column_stack([np.diag(low['r']),np.diag(high['r'])])
 u=np.r_[low['r'],high['r']];secs=2*n
 masscoeff=np.maximum(np.tile(dx,2)*p['fiber_ratio'],u*np.radians(ang)/p['working_strain'])*1e3*p['rho_m']/p['sigma0']
 zbase=base*b['h0']
 fp,mp=tension_reactions(passive,passive['T'],b['nodes'],zbase)
 unit=np.eye(n)*1e3
 B=np.empty((n+1,secs));V=B.copy()
 for i in range(secs):
  route=[low,high][i//n]
  f,m=tension_reactions(route,unit[i%n],b['nodes'],zbase)
  B[:,i]=m[:,1];V[:,i]=f[:,2]
 Z=width*AP**2*p['porosity_factor']/6;A=width*AP*p['porosity_factor']
 N=np.ones(n+1);N[0]=anchors
 check=np.arange(0 if sector=='all' else 1,n)
 V0=fp[:,2];B0=mp[:,1]
 U=[];rhs=[]
 for i,j in product([-1.,1.],repeat=2):
  U.extend(((i*B/Z+j*V/A)*1e-6)[check])
  rhs.extend((N*limit-(i*B0/Z+j*V0/A)*1e-6)[check])
 if extra_mass_cap is not None:
  U.append(masscoeff);rhs.append(extra_mass_cap)
 bounds=[(0,None)]*n+[(0,0 if name in ['sail','short','fat','ligament'] else None)]*n
 ans=linprog(masscoeff,A_ub=U,b_ub=rhs,A_eq=arms,b_eq=resid/1000,bounds=bounds,method='highs')
 if not ans.success:
  return dict(feasible=False,reason='infeasible' if ans.status==2 else ans.message),None
 assert np.max(abs(arms@ans.x*1000-resid))<2e-4
 margin=(np.abs(B@ans.x+B0)/Z+np.abs(V@ans.x+V0)/A)*1e-6/N
 assert max(margin[check])<=limit+1e-5
 share=ans.x[n:]*high['r']/(resid/1000+1e-20)
 result=dict(feasible=True,reason='ok',minimum_kg=ans.fun,high_root_share=share[0],max_MPa=margin[check].max(),peak_total_kN=max(ans.x[:n]+ans.x[n:]),anchor_MPa=margin[0],neck_high_share=share[b['nd']],residual_Nm=np.max(abs(arms@ans.x*1000-resid)))
 detail=dict(share=share,high_kN=ans.x[n:],low_kN=ans.x[:n],guide_MPa=margin[:-1])
 return result,detail
def solve_lp(b):
 rows=[];lines=[]
 for key,load,anchors,stress,width in product(['short','fat','muscle','ligament','mixed'],['stand','pull'],[5,10,20],[60.,100.,150.,200.],[.025,.04,.06]):
  r,detail=lp(b,key,load,limit=stress,width=width,anchors=anchors,cap=.60 if key!='mixed'else .35)
  meta=dict(profile=key,load=load,anchors=anchors,stress_limit_MPa=stress,width_m=width)
  rows.append(dict(**meta,**r))
  if r['feasible'] and anchors==10 and width==.04:
   for j in range(len(b['joints'])):lines.append(dict(**meta,cut=j,**{k:v[j]for k,v in detail.items()}))
 df=pd.DataFrame(rows);csvout(df,RES/'inverse_lp.csv');csvout(pd.DataFrame(lines),RES/'inverse_path_shares.csv')
 print(df.query('width_m==0.04 and anchors==10 and stress_limit_MPa==100').round(3)[['profile','load','feasible','minimum_kg','peak_total_kN','high_root_share']].to_string(index=False))
 # infer minimum feasible stress by bisection for selected designs and three angular demands
 records=[]
 for key,load,anc in product(['short','fat','muscle','ligament','mixed'],['stand','pull'],[5,10,20]):
  cap=.35 if key=='mixed'else .6
  low,high=0.,800.
  for _ in range(16):
   mid=(low+high)/2
   r,_=lp(b,key,load,limit=mid,anchors=anc,cap=cap)
   if r['feasible']:high=mid
   else:low=mid
  records.append(dict(profile=key,load=load,anchors=anc,min_feasible_MPa=high,lower_bound_MPa=low))
 csvout(pd.DataFrame(records),RES/'feasibility.csv')
def crossovers(b):
 rows=[];maprows=[]
 for load,match in product(['stand','pull','reverse','step'],['native','fixed','ballast']):
  ref=loading(b,'short',match,load);M0=ref['M'][:,1];T0=ref['T']
  low=ref['act']['h'];dh=b['h1']-b['h0']
  for fill in np.linspace(0,1,21):
   q,d=mix(b,1.,fill,match);F,M=force_moment(b,d,*LOADS[load])
   def trial(eta):return M[:,1]/path(b,.70,eta)['r']
   def zero(fun):
    if fun(0.)<=0:return 0.
    if fun(1.)>0:return np.nan
    return brentq(fun,0.,1.)
   peak=zero(lambda e:max(trial(e))-max(T0))
   every=zero(lambda e:max(trial(e)/T0)-1.)
   # Closed-form threshold for horizontal tension at each joint
   ratio=M[:,1]/M0;crit=(ratio-1.)*(low[1:]+low[:-1])/(dh[1:]+dh[:-1])
   idx=int(np.argmax(crit))
   rows.append(dict(load=load,matching=match,fill=fill,min_capture_peak=peak,min_capture_all=every,root_horizontal=crit[0],max_horizontal=crit[idx],worst_cut=idx,added_kg=q[0,0]-ref['q'][0,0]))
   if match!='ballast' and load in ['stand','pull']:
    for eta in np.linspace(0,1,41):
     T=trial(eta)
     h=low+eta*dh;tx=M[:,1]/((h[1:]+h[:-1])*.5)
     guide=abs(np.diff(tx))*(h-.34*b['h0'])[1:-1]
     maprows.append(dict(load=load,matching=match,fill=fill,capture=eta,peak_T_ratio=max(T)/max(T0),peak_B_ratio=guide.max()/max(abs(ref['mom'][1:-1,1])),worst_T_ratio=max(T/T0),pitch_I_ratio=inert(q)[1,1]/inert(ref['q'])[1,1]))
 df=pd.DataFrame(rows);csvout(df,RES/'thresholds.csv');csvout(pd.DataFrame(maprows),RES/'response_surface.csv')
 print(df.query("fill==1 and matching!='ballast'").round(4).to_string(index=False))
def geometry_challenge(b):
 # The static projected guide moment can remain constant even with a large force reduction.
 x=b['nodes'][:,0];h=.7*b['h0'];n=len(h)
 ref=loading(b,'short');M=ref['M'][:,1]
 def metrics(z,y,base,external):
  tx=2*external/(z[1:]+z[:-1]);B=abs(np.diff(tx))*(z-base)[1:-1]
  t=tx*np.hypot(1.,np.diff(b['nodes'][:,2]+z)/np.diff(x))
  return [t.max(),B.max(),B[2:].max(),np.median(B),np.argmax(B)+1]
 records=[]
 for load,match in product(['stand','pull'],['native','fixed']):
  r=loading(b,'short',match,load);t=loading(b,'muscle',match,load)
  for base in [0.,.20,.34,.50]:
   zbase=base*b['h0'];r0=metrics(h,x,zbase,r['M'][:,1])
   # deliberately bounded shapes and height perturbations
   for design,H,D in [('uniform_factor_1.4_same_load',1.4*h,r),('uniform_factor_1.4_thick',1.4*h,t),
        ('nominal',t['act']['h'],t),('parallel_offset',h+.09,t),
        ('posterior_high',h+(.15+.65*(1-(x-x.min())/np.ptp(x)))*(b['h1']-b['h0']),t),
        ('anterior_high',h+(.15+.65*(x-x.min())/np.ptp(x))*(b['h1']-b['h0']),t),
        ('posterior_taper',h+np.clip(.82-.14*np.arange(n),.20,.82)*(b['h1']-b['h0']),t)]:
    u=metrics(H,x,zbase,D['M'][:,1])
    if design=='uniform_factor_1.4_same_load' and base==0:assert abs(u[1]/r0[1]-1)<2e-14
    assert np.all(H<=b['h1']+1e-7)
    records.append(dict(design=design,load=load,match=match,root_offset=base,peak_T_ratio=u[0]/r0[0],peak_B_ratio=u[1]/r0[1],peak_B_skip2_ratio=u[2]/r0[2],median_B_ratio=u[3]/r0[3],argmax=u[4]))
 df=pd.DataFrame(records);csvout(df,RES/'geometry_challenge.csv')
 print(df.query("match=='native' and load=='stand' and root_offset==0").round(3).to_string(index=False))
def crossover_mass(b):
 rows=[]
 for fill,angle,sigma,lf,load in product([0.,.10,.55,1.],[0.,1.,3.,6.,9.,12.],[.15,.30,.55],[.35,.55,1.],['stand','pull']):
  def calc(key,t,eta):
   u=loading(b,key,'native',load,fill=t,capture=eta,excursion_deg=angle,sigma0=sigma*1e6,fiber_ratio=lf)
   return u['muscle_kg'].sum(),u['q'][0,0]
  w0,m0=calc('short',0.,0.)
  w,m=calc('muscle',fill,.6)
  rows.append(dict(fill=fill,load=load,excursion_deg=angle,sigma_MPa=sigma,fibre_length_fraction=lf,low_kg=w0,high_kg=w,added_kg=m-m0,capacity_difference_kg=w0-w,offset_ratio=(w0-w)/(m-m0)))
 csvout(pd.DataFrame(rows),RES/'force_excursion.csv')
if __name__=='__main__':
 b=read_basis();crossovers(b);geometry_challenge(b);crossover_mass(b);solve_lp(b)
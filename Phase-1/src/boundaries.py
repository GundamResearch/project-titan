"""Isolation of nuisance parameters and counterfactual transfer of the geometry.
None of the grafts represents a proposed Allosaurus or Tyrannosaurus anatomy.
"""
import numpy as np,pandas as pd
from network import *
from itertools import product
def transfer():
 rows=[];opt=[]
 ac=read_basis();inc=ac['h1']-ac['h0']
 for sp in ['acro','allo','rex']:
  b=read_basis(sp);s=float(b['ga'])/float(ac['ga']);q,d=mix(b,0.,0.)
  m=force_moment(b,d)[1][:,1]
  for label,extra in [('length_scaled',s*inc),('proportional',inc/ac['h0']*b['h0'])]:
   g=b|{'h1':b['h0']+extra}
   l=path(g,.70,0);h=path(g,.70,.60)
   a=net(g,False,'shear',w=s*WW,ap=s*AP,EA=540000*s*s)
   c=net(g,True,'shear',w=s*WW,ap=s*AP,EA=540000*s*s)
   gain=energies(c['K'])/energies(a['K'])
   rows.append(dict(host=sp,artificial_extension=label,length_scale=s,peak_force_ratio=max(m/h['r'])/max(m/l['r']),peak_low_BW=max(m/l['r'])/(q[0,0]*G),peak_high_BW=max(m/h['r'])/(q[0,0]*G),mode1=gain[0],mode13=gain[-1],min_low=float(min(g['h0'])),first_below=int(np.min(np.where(gain<1)[0])+1)if np.any(gain<1)else np.nan))
   for k,v in enumerate(gain,1):opt.append(dict(host=sp,extension=label,pattern=k,gain=v))
 csvout(pd.DataFrame(rows),RES/'host_transfer.csv');csvout(pd.DataFrame(opt),RES/'host_patterns.csv')
 print(pd.DataFrame(rows).round(3).to_string(index=False))
def section_required():
 b=read_basis();rows=[]
 for key,ld,bas in product(PROFILES,['stand','pull','lateral','step'],[0.,.20,.34,.50]):
  o=loading(b,key,load=ld,root_fraction=bas)
  m=abs(o['mom'][:,1]);f=abs(o['f'][:,2])
  for allow in [60.,100.,150.,200.]:
   # Geometric width which attains the specified tensile/compressive stress screen
   # Z = kappa w AP^2/6. Same material reduction used for direct compressive term.
   w=(6*m/AP**2+f/AP)/(.70*allow*1.e6)
   for j,v in enumerate(w):
    rows.append(dict(profile=key,load=ld,base_fraction=bas,limit_MPa=allow,guide=j,end=j in [0,21],bending_Nm=m[j],axial_N=f[j],needed_width_mm=1000*v,equivalent_nominal_roots=v/.04))
 a=pd.DataFrame(rows);csvout(a,RES/'width_needed.csv')
 print(a.query('base_fraction==.34 and limit_MPa==100 and load=="stand" and not end').groupby('profile').needed_width_mm.max().round(3))
def density_sensitivity():
 # Positive re-weighting of actual portions of oriented shells above explicitly
 # specified regional z planes. Restrict to these dorsal portions, leaving the core.
 # Raw moments by half-space clipping (z), then by orthogonal x-cut.
 from packing import clip
 b=read_basis();items=[]
 def half_vol(T,zz,x):
  A=T if x is None else clip(T,0,x)
  A=clip(A,2,zz)
  if len(A)==0:return np.zeros((4,4))
  # choose origin where both ignored caps meet: x=x_cut and z=z_cut.
  return rawmom(A,np.array([x or 0.,0.,zz]))
 Qs={};Ds={}
 for k in ['sail','hump']:
  segs=build(k)[0];dq=[];dd=[]
  for u in segs:
   if u.group not in ('Torso','Sail','Tail','Neck'):continue
   z={'Torso':.38,'Tail':.38,'Neck':.18,'Sail':-4.}[u.group]
   qa=half_vol(u.T,z,None);qb=np.array([half_vol(u.T,z,x) for x in b['joints'][:,0]])
   assert np.min(np.linalg.eigvalsh(qb))>-1e-9
   dq.append((qa,u.rho,u.group));dd.append((qb,u.rho))
  Qs[k]=dq;Ds[k]=dd
 for key,rho,ld in product(PROFILES,[None,850.,900.,950.,1000.,1060.,1100.],['stand','pull']):
  o=loading(b,key,load=ld)
  q,d=o['q'].copy(),o['d'].copy()
  a,t=PROFILES[key];V=0.
  for k,w in [('sail',1-t),('hump',t)]:
   for i,(vol,dens,group)in enumerate(Qs[k]):
    if not a and group=='Sail':continue
    V+=w*vol[0,0]
    if rho is None:continue
    q+=w*vol*(rho-dens);d+=w*Ds[k][i][0]*(rho-dens)
  M=force_moment(b,d,*LOADS[ld])[1][:,1]
  T=(M-o['pas']['T']*o['pas']['r'])/o['act']['r']
  assert min(T)>-1e-5
  items.append(dict(profile=key,density=rho,load=ld,volume_m3=V,peak_kN=T.max()/1000,required_muscle_kg=1060*T@o['lf']/300000,**describe(q)))
 v=pd.DataFrame(items);csvout(v,RES/'density_sensitivity.csv')
 print(v.query("density in [900.,1060.] and load=='stand'")[['profile','density','volume_m3','kg','peak_kN']].round(2).to_string(index=False))
def assumptions():
 r=[]
 for sp in ['acro','allo','rex']:
  for inflate,vol,smooth,nd,nc in product([True,False],['published','mesh'],[True,False],[12,13,14],[8,9]):
   b=make_basis(sp,nd,nc,vol,inflate,smooth=smooth)
   for key in (['short','muscle']if sp=='acro'else [sp]):
    o=loading(b,key)
    x=pack(o)
    gain=np.ones(nd)
    if sp=='acro':
     a=net(b,False,'shear');c=net(b,True,'shear')
     gain=energies(c['K'])/energies(a['K'])
    r.append(dict(sp=sp,profile=key,inflate=inflate,volume=vol,smooth=smooth,nd=nd,nc=nc,mode1=gain[0],mode_end=gain[-1],**x))
 a=pd.DataFrame(r);csvout(a,RES/'morphology.csv')
 print(a.groupby('profile')[['mode1','mode_end','peak_extensor_N','interior_MPa']].agg(['min','max']).round(3).to_string())
if __name__=='__main__':transfer();section_required();density_sensitivity();assumptions()
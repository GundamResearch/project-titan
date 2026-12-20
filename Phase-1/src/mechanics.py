"""Neutral sagittal inverse statics and off-axis stress screens (SI).
Terminal reactions and interior guide resultants are distinct.
"""
from __future__ import annotations
import numpy as np,pandas as pd
from scipy.optimize import brentq
from axis import *
from paths import *
# muscle capture of excess spine height, passive capture, passive area at reference section (mm2)
ROUTES={'short':(0.,0.,0.),'sail':(0.,0.,0.),'fat':(0.,0.,0.),'muscle':(.60,0.,0.),
        'ligament':(0.,.90,4500.),'mixed':(.35,.80,2500.),'allo':(0.,0.,0.),'rex':(0.,0.,0.)}
# all reaction vectors at skull (N), acceleration (m s-2) and rotation (rad s-2)
LOADS={'stand':((0,0,0),(0,0,0),(0,0,0)),
       'pull':((3000,0,-4000),(0,0,0),(0,0,0)),
       'reverse':((-3000,0,-4000),(0,0,0),(0,0,0)),
       'lateral':((0,3000,-1000),(0,0,0),(0,0,0)),
       'release':((1000,0,3000),(0,0,0),(0,0,0)),
       'step':((0,0,0),(.7,.25,1.8),(0,.55,.15))}
DEFAULT={'fraction':.70,'passive_fraction':.85,'modulus':120e6,'prestrain':.03,'sigma0':300e3,'rho_m':1060.,'fiber_ratio':.55,
 'working_strain':.25,'excursion_deg':3.,'root_fraction':.34,'width_m':.04,'porosity_factor':.7,'stress_budget':100e6}
def fossil_ap():
 d=pd.read_csv(ROOT/'data/fossil_measurements.csv')
 base=d.AP_base_mm.dropna().iloc[0]/1000
 return base*d.loc[d.specimen=='NCSM_14345','femur_mm'].iloc[0]/d.loc[d.specimen=='OMNH_10146','femur_mm'].iloc[0]
AP=fossil_ap()
def sized(b):
 return b['ga']/BOUNDS['acro'][-1]
def tension_reactions(line,T,nodes,zbase):
 """Force on consecutive guides from neighboring tension links.
 zbase is a vector of heights above joint centres. A skull end is a boundary reaction.
 """
 v=line['u']*T[:,None]
 f=np.vstack([v,np.zeros(3)])-np.vstack([np.zeros(3),v])
 lever=line['tips']-nodes
 lever[:,2]=np.maximum(0.,lever[:,2]-zbase)
 return f,np.cross(lever,f)
def passives(b,key,params,area=None,cap=None):
 h0=b['h0'];area0=ROUTES[key][2]if area is None else area
 cap=ROUTES[key][1]if cap is None else cap
 p=path(b,params['passive_fraction'],cap)
 taper=np.clip(((h0[:-1]+h0[1:])*.5/(.30*sized(b)))**2,.14,1.)
 p['area']=area0*1e-6*sized(b)**2*taper
 p['EA']=params['modulus']*p['area']
 p['T']=p['EA']*params['prestrain']
 return p
def loading(b,key,match='native',load='stand',**kwargs):
 pr=DEFAULT|kwargs
 a,t=PROFILES.get(key,(0.,0.))
 a=pr.get('retained',a);t=pr.get('fill',t)
 g=b
 if 'shift' in pr:
  k=float(pr['shift'])
  g=b|dict(nodes=b['nodes']+[0.,0.,k],joints=b['joints']+[0.,0.,k],h0=b['h0']-k,h1=b['h1']-k)
 q,d=mix(g,a,t,match)
 if 'mass_scale' in pr:q*=pr['mass_scale'];d*=pr['mass_scale']
 vec,acc,ang=LOADS[load] if isinstance(load,str)else load
 F,M=force_moment(g,d,vec,acc,ang)
 act=path(g,pr['fraction'],pr.get('capture',ROUTES[key][0]))
 pas=passives(g,key,pr,pr.get('area'),pr.get('pass_capture'))
 rem=M[:,1]-pas['T']*pas['r'];antarm=.55*(b['h0'][:-1]+b['h0'][1:])*.5
 T=np.maximum(0,rem)/act['r'];A=np.maximum(0,-rem)/antarm
 assert np.all(act['r']>0) and np.allclose(T*act['r']+pas['T']*pas['r']-A*antarm,M[:,1],atol=1e-7)
 basal=pr['root_fraction']*g['h0']
 f1,m1=tension_reactions(act,T,g['nodes'],basal)
 f2,m2=tension_reactions(pas,pas['T'],g['nodes'],basal)
 _,s1=tension_reactions(act,T,g['nodes'],0.)
 _,s2=tension_reactions(pas,pas['T'],g['nodes'],0.)
 # short antagonist along the ventral side, relieved locally without loading spine tips
 f=f1+f2;mom=m1+m2
 # compressive reaction estimate projected on the cranial axis. Positive = compression across joint.
 comp=T*act['u'][:,0]+pas['T']*pas['u'][:,0]+A-F[:,0]
 dx=np.diff(g['nodes'][:,0]);exc=np.radians(pr['excursion_deg'])
 ratios=pr['fiber_ratio']
 lf=np.maximum(dx*ratios,act['r']*exc/pr['working_strain'])
 la=np.maximum(dx*ratios,antarm*exc/pr['working_strain'])
 mass=(T*lf+A*la)*pr['rho_m']/pr['sigma0']
 # nominal section, base width assumed. The same section is deliberately used throughout the screen.
 b_ap=pr.get('AP_m',AP)*sized(g);w=pr['width_m']*sized(g);qfac=pr['porosity_factor']
 Z=qfac*w*b_ap**2/6
 sig=abs(mom[:,1])/Z+abs(f[:,2])/(qfac*w*b_ap)
 # tip-only route for off-axis forces; solve how much lateral guide force a specified share would require
 ty=M[:,0];yaw=M[:,2]
 return dict(g=g,q=q,d=d,F=F,M=M,act=act,pas=pas,antarm=antarm,T=T,A=A,f=f,mom=mom,s=s1+s2,sigma=sig,compression=comp,lf=lf,muscle_kg=mass,roll=ty,yaw=yaw,pars=pr)
def pack(o):
 g=o['g'];j=g['nd'];a=o['act'];p=o['pas'];m=o['M'][:,1]
 T=o['T'];A=o['A'];B=abs(o['mom'][:,1]);Bj=abs(o['s'][:,1]);sf=o['sigma']
 return dict(kg=o['q'][0,0],root_Nm=m[0],neck_Nm=m[j],torsion_Nm=max(abs(o['roll'])),yaw_Nm=max(abs(o['yaw'])),root_arm_m=a['r'][0],neck_arm_m=a['r'][j],peak_extensor_N=T.max(),root_extensor_N=T[0],neck_extensor_N=T[j],peak_antagonist_N=A.max(),passive_root_N=p['T'][0],passive_root_Nm=p['T'][0]*p['r'][0],peak_compression_N=max(o['compression']),required_muscle_kg=o['muscle_kg'].sum(),required_muscle_noexc_kg=((T+A)*np.diff(g['nodes'][:,0])).sum()*o['pars']['fiber_ratio']*o['pars']['rho_m']/o['pars']['sigma0'],peak_interior_joint_Nm=Bj[1:-1].max(),peak_interior_root_Nm=B[1:-1].max(),critical_interior_guide=np.argmax(B[1:-1])+1,pelvic_anchor_Nm=B[0],skull_anchor_Nm=B[-1],interior_MPa=max(sf[1:-1])*1e-6,anchor_if_one_MPa=sf[0]*1e-6,anchor_if_five_MPa=sf[0]*.2e-6,interior_reserve=o['pars']['stress_budget']/max(sf[1:-1].max(),1e-9))
def sections(o,key,load,match):
 g=o['g'];a=o['act'];p=o['pas']
 r=[]
 for i,(x,y,z)in enumerate(g['joints']):
  r.append(dict(profile=key,load=load,matching=match,cut=i,region='trunk'if i<g['nd']else 'neck',x=x,z=z,distal_kg=o['d'][i,0,0],gravity_lever_kgm=o['d'][i,1,0]-x*o['d'][i,0,0],pitch_Nm=o['M'][i,1],roll_Nm=o['roll'][i],yaw_Nm=o['yaw'][i],r_m=a['r'][i],passive_r_m=p['r'][i],active_N=o['T'][i],antagonist_N=o['A'][i],passive_N=p['T'][i],compression_N=o['compression'][i],fibre_m=o['lf'][i],minimum_muscle_kg=o['muscle_kg'][i]))
 return r
def guides(o,key,load,match):
 g=o['g'];r=[]
 for i,(x,y,z)in enumerate(g['nodes']):
  r.append(dict(profile=key,load=load,matching=match,guide=i,x=x,z=z,boundary=(i==0 or i==len(g['nodes'])-1),active_z=o['act']['tips'][i,2],passive_z=o['pas']['tips'][i,2],Fx_N=o['f'][i,0],Fz_N=o['f'][i,2],Mj_Nm=o['s'][i,1],Mroot_Nm=o['mom'][i,1],screen_MPa=o['sigma'][i]*1e-6))
 return r
def trial():
 b=read_basis();s=[];cuts=[];guides_all=[]
 for mat in ('native','fixed','ballast'):
  for load in LOADS:
   for name in PROFILES:
    o=loading(b,name,mat,load)
    s.append(dict(profile=name,matching=mat,load=load,**pack(o)))
    cuts+=sections(o,name,load,mat);guides_all+=guides(o,name,load,mat)
 df=pd.DataFrame(s);csvout(df,RES/'statics.csv');csvout(pd.DataFrame(cuts),RES/'cuts.csv');csvout(pd.DataFrame(guides_all),RES/'guide_loads.csv')
 print(df[(df.matching=='native')&df.load.isin(['stand','pull'])][['profile','load','root_arm_m','peak_extensor_N','passive_root_Nm','peak_interior_root_Nm','required_muscle_kg','interior_MPa','anchor_if_five_MPa']].round(3).to_string(index=False))
 for sp in ['acro','allo','rex']:
  g=read_basis(sp)
  for name in (['short','sail','muscle','mixed'] if sp=='acro'else [sp]):
   for l in ['stand','fractional_pull']:
    q,d=mix(g,*PROFILES.get(name,(0.,0.)))
    f=np.array([.04,0,-.055])*q[0,0]*G if l=='fractional_pull'else np.zeros(3)
    o=loading(g,name,'native',(f,[0]*3,[0]*3));v=pack(o);L=g['ga'];W=q[0,0]*G
    yield dict(taxon=sp,profile=name,load=l,mass=q[0,0],GA_m=L,cranial_CoM_GA=q[1,0]/q[0,0]/L,demand_root_M_WL=v['root_Nm']/(W*L),demand_neck_M_WL=v['neck_Nm']/(W*L),active_peak_W=v['peak_extensor_N']/W,root_arm_GA=v['root_arm_m']/L,axial_muscle_fraction=v['required_muscle_kg']/q[0,0],pitchI_ML2=inert(q)[1,1]/(q[0,0]*L**2))
if __name__=='__main__':csvout(pd.DataFrame(list(trial())),RES/'comparison.csv')
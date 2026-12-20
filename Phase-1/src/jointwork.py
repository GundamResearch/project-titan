"""Independent mechanical-power balance using inverse dynamics of the two legs."""
import numpy as np,pandas as pd
from gait import *
def inverse(key='short',match='native',n=720,p=None,b=None,system=None,split='nearest'):
 a=simulate(key,match,n,p,b,True) if system is None else system
 c=corner_forces(a['l'],a['r'],a['zmp'],a['F'],a['yaw'],p,split)
 if system is None:assert c['minimum'].min()>=-1.e-7 and c['mu'].max()<=.65 and a['F'][:,2].min()>0
 Gf=np.concatenate([c['friction'],c['normal'][:,:,None]],2)
 Gp=np.concatenate([c['xy'],np.zeros((n,8,1))],2)
 dt=a['dt'];HAT=a['segments']['HAT']
 fields=dict(phase=a['u'],mu=c['mu'],fraction_left=c['lambda_left'])
 work_seg=[];energy_legs=0.;powall=np.zeros(n)
 for suf,leg,sl,side in [('_L','l',slice(0,4),'L'),('','r',slice(4,8),'R')]:
  Fcontact=Gf[:,sl].sum(1);Mcontact=np.cross(Gp[:,sl],Gf[:,sl]).sum(1)
  residualF=-Fcontact;residualM=-Mcontact
  fields[side+'_Fz']=Fcontact[:,2]
  for j,name,prox in [('mtp','PD','MT'),('ankle','MT','Shank'),('knee','Shank','Thigh'),('hip','Thigh',None)]:
   segment=a['segments'][name+suf]
   parent=HAT if prox is None else a['segments'][prox+suf]
   pivot=a[leg][j];residualF=residualF+segment['F'];residualM=residualM+segment['M']
   torque=residualM-np.cross(pivot,residualF)
   spin=segment['omega']-parent['omega']
   power=np.sum(torque*spin,axis=1)
   powall+=power;energy_legs+=np.maximum(power,0).sum()*dt
   fields[side+'_'+j+'_My_Nm']=torque[:,1]
   fields[side+'_'+j+'_power_W']=power
   work_seg.append(dict(side=side,joint=j,positive_J=np.maximum(power,0).sum()*dt,negative_J=np.minimum(power,0).sum()*dt,peak_moment_Nm=norm(torque).max(),peak_sagittal_Nm=abs(torque[:,1]).max()))
 fields['power_W']=powall;fields['dEdt_W']=derivative(a['E'],dt)
 error=powall-fields['dEdt_W']
 D=dict(mass=a['m'],body_positive_J=work(a['E']),joint_positive_J=energy_legs,joint_negative_J=np.minimum(powall,0).sum()*dt,net_J=powall.sum()*dt,power_RMS_relative=norm(error)/norm(powall),power_peak_scaled=max(abs(error))/max(abs(powall)),joint_COT=energy_legs/(a['m']*G*p['period']*p['speed']),min_margin_m=a['slack'].min(),max_mu=c['mu'].max(),max_Ferror_N=c['err'].max(),max_Merror_Nm=c['momenterr'].max())
 # separate positive and negative sums across joints are the appropriate pair
 D['net_negative_all_joints_J']=D.pop('joint_negative_J');D['joint_negative_J']=sum(s['negative_J'] for s in work_seg)
 return D,fields,work_seg
def main():
 b=read_basis();p=read_json(RES/'gait_preset.json');rows=[];fields=[];joints=[]
 for name in PROFILES:
  for match in ['native','fixed','ballast']:
   for label,pr in [('nominal',p),('slower',p|dict(speed=1.65,period=1.5))]:
    meta=dict(profile=name,match=match,trial=label)
    d,fd,js=inverse(name,match,720,pr,b);rows.append(dict(**meta,**d))
    if label=='nominal' and match=='native':fields.append(pd.DataFrame(dict(**meta,**fd)))
    joints.extend([dict(**meta,**j)for j in js])
 df=pd.DataFrame(rows);csvout(df,RES/'inverse_work.csv');csvout(pd.DataFrame(joints),RES/'lower_limb_joints.csv')
 csvout(pd.concat(fields),RES/'work_trace.csv')
 print(df.query("trial=='nominal' and match=='native'")[['profile','body_positive_J','joint_positive_J','net_J','power_RMS_relative','max_mu','min_margin_m']].to_string(index=False))
 wc=[dict(profile=k,n=n,**inverse(k,'native',n,p,b)[0])for k in ['short','muscle']for n in [360,720,1440,2880,5760,11520]]
 print('high resolution',wc[-1]);csvout(pd.DataFrame(wc),RES/'inverse_work_convergence.csv')
 assert df.power_RMS_relative.max()<.002
if __name__=='__main__':main()
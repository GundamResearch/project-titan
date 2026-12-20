"""Refinement and adverse tests of the fixed-trajectory work comparison.
The alternative mass budgets remove only low-body torso or tail mass.
Force allocation changes within the same finite contact pads.
"""
from competition import *
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
SPLITS=['nearest','ramp','middle','front','back']
@lru_cache(None)
def setup():return read_basis(),read_json(RES/'gait_preset.json')
def evaluate(case):
 mt,pat,amp,ph,n=case
 b,p=setup()
 both=[];memo={}
 for lo,key in [(True,'short'),(False,'ligament')]:
  a,th,tau,rates,c,ok=articulated(b,key,mt,p,n,amp,ph,pat)
  if n%100==0:
   # Demand right and left limiting consistency at heel-contact and toe-off.
   # The force on an arriving or departing foot is set to zero at that instant.
   for foot,shift in [('l',0.),('r',.5)]:
    a[foot]['stance']=np.abs((a['u']+shift+.5)%1-.5)<.5*p['duty']-1.e-9
   a['slack']=support(a['l'],a['r'],a['zmp'],p)
  slack=a['slack'].min();minFz=a['F'][:,2].min()
  center=a['CoM'].mean(0)
  joint=0.
  law=[]
  for split in SPLITS:
   meta=dict(mass_kg=a['m'],mean_x=center[0],mean_z=center[2],margin_m=slack,minFz_N=minFz)
   if slack< -1.e-8 or minFz<=0:
    law.append(dict(**meta,ok=False,reason='outside support'))
    continue
   inv,fields,seg=inverse(key,mt,n,p,b,system=a,split=split)
   pw=inv['joint_positive_J']
   if split=='nearest':
    joint=pw
    memo[(lo,mt,pat,amp,ph,n)]=(th,tau,rates,joint,a['dt'],slack)
    screen=analyze(b,p,mt,pat,amp,ph,n,lo,'volume','compatible',.03,1,memo)
   err=norm(fields['power_W']+(tau*rates).sum(1)-fields['dEdt_W'])/norm(fields['dEdt_W'])
   assert inv['max_Ferror_N']<1.e-5 and inv['max_Merror_Nm']<1.e-5
   jump=np.max(abs(fields['fraction_left']-np.roll(fields['fraction_left'],1)))
   good=inv['max_mu']<=.65
   law.append(dict(**meta,ok=good,reason='available' if good else 'friction',leg_J=pw,axial_J=screen['axial_J'],total_J=pw+screen['axial_J'],max_mu=inv['max_mu'],balance_rel=err,peak_step_share=jump))
  both.append(law)
 results=[]
 for i,s in enumerate(SPLITS):
  l,h=both[0][i],both[1][i]
  feasible=l['ok'] and h['ok']
  row=dict(match=mt,pattern=pat,amp=amp,phase=ph,n=n,split=s,feasible=feasible)
  for pre,a in [('low_',l),('high_',h)]:
   row.update({pre+k:v for k,v in a.items()})
  if feasible:
   for k in ['total_J','leg_J','axial_J']:row['delta_'+k]=h[k]-l[k]
  results.append(row)
 return results
def main():
 cases=list(product(['native','fixed','ballast','trunk','tail'],['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.],[1440]))
 cases+=list(product(['native'],['smooth','neck','compensated','alternating'],[.5,1.,2.,4.],[0.,90.,180.,270.],[2880]))
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  out=[r for rows in pool.map(evaluate,cases,chunksize=3)for r in rows]
 d=pd.DataFrame(out);csvout(d,RES/'work_robustness.csv')
 a=d[d.feasible].groupby(['match','split','n']).delta_total_J.agg(['count','min','median','max'])
 csvout(a.reset_index(),RES/'work_robust_summary.csv')
 print(a.round(3))
 c=pd.read_csv(RES/'work_competition.csv').query("pretension=='compatible' and material_rule=='volume' and terminals==1")
 z=d.query("split=='nearest' and n==1440").merge(c,on=['match','pattern','amp','phase'])
 print('1440 vs720',len(z),'max |J|',max(abs((z.delta_total_J-z.delta_J).dropna())),'contact flips',sum(z.feasible_x!=z.feasible_y))
 z=d.query("n==2880").merge(d.query("n==1440"),on=['match','pattern','amp','phase','split'])
 print('2880 vs1440',len(z),'max |J|',max(abs((z.delta_total_J_x-z.delta_total_J_y).dropna())),'contact flips',sum(z.feasible_x!=z.feasible_y))
 print('peak relative balance error',d[['low_balance_rel','high_balance_rel']].max().max())
if __name__=='__main__':main()
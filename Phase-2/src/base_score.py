"""Reduce released full-vertebra summaries to O decisions. Numeric response matrices only."""
from whole import STEMS,compute
from sections import O,OUT,save,write
from support3d import quantities
from itertools import product
import json,sys,os
import pandas as pd,numpy as np
from scipy.linalg import block_diag
def read(levels=(40,56,76),shift=0.,solver='auto'):
 data={}
 for n,stem in product(levels,STEMS):
  case=(stem,n,shift,solver)
  f=OUT/'work/whole'/f'{stem}_{n}_{shift}_{solver}.json'
  if not f.exists() and '--partial'in sys.argv:continue
  row=compute(case)
  key=(n,row['m3'])
  data.setdefault(key,{})[row['member']]=row
 return data
def matrix(v,key):
 return np.array(v['clamps'][key]['C'])
def stats(c,d,pre=''):
 z=np.array([d,d,d,d])
 P=block_diag(*z)*np.array([[-1.],[1.],[-1.],[1.]])
 Q=P@c@P.T
 D=Q[0,0]+Q[1,1]
 O=Q[:2,:2].sum()
 return dict(**quantities(Q,pre),**{pre+'diag':D,pre+'both':O,pre+'left':Q[0,0],pre+'right':Q[1,1],pre+'cross':Q[0,1]})
def assemble(data):
 out=[];links=[];ports=[]
 for (n,z),pair in data.items():
  if len(pair)!=2:continue
  a,b=pair['cranial'],pair['caudal']
  u,v=np.array(a['location'])[1],np.array(b['location'])[0]
  t=v-u;gap=np.linalg.norm(t[1:]);d=t[1:]/gap
  arm=u[2]*d[0]-u[1]*d[1]
  links.append(dict(m3=z,n=n,shift=a['shift'],sag_length=gap,ml_offset=t[0],delta_ap=t[1],delta_dv=t[2],inclination=np.degrees(np.arctan2(*d[::-1])),origin_arm=arm,ratio=arm/gap,usable=arm>0 and t[1]>0,cranial_ap=u[1],cranial_dv=u[2],caudal_ap=v[1],caudal_dv=v[2]))
  for g in (a,b):
   base=matrix(g,'window')
   q0=stats(base,[1.,0.])
   small={k:h for k,h in g.items()if k not in ['location','clamps']}
   at=np.array(g['location'])
   for key,vals in g['clamps'].items():
    if not vals['ok']:continue
    C=matrix(g,key)
    down=stats(C,[1.,0.])
    diagnostics={k:vals[k]for k in ['support','relres','equilibrium','moment_error','reciprocity','nfreedofs','method']}
    compare=dict(shift_Q=down['paired']-q0['paired'],relative_diag=down['diag']/q0['diag'],relative_both=down['both']/q0['both'],relative_left=down['left']/q0['left'],relative_right=down['right']/q0['right'])
    oblique=stats(C,d,'angle_')
    l=np.abs(at[0]-at[1])
    out.append(dict(**small,bc=key,**diagnostics,**down,**compare,**oblique,net_couple=l[0]/g['height_source'],min_change=vals.get('min_free_change',0.)))
    ports.append(dict(n=n,m3=z,id=g['id'],member=g['member'],bc=key,**{f'c{i}{j}':C[i,j]for i in range(8)for j in range(i,8)}))
 return pd.DataFrame(out),pd.DataFrame(links),pd.DataFrame(ports)
def score(data,tag=''):
 t,l,m=assemble(data)
 cols=['paired','shift_Q','relative_diag','relative_both','relative_left','relative_right','angle_paired','offset','reverse','ap_length','net_couple']
 per=t.groupby(['n','bc','m3'])[cols].median().reset_index()
 group=per.groupby(['n','bc'])[cols].median().reset_index()
 group=group.merge(per.groupby(['n','bc']).agg(specimens=('m3','size'),n_pass=('paired',lambda x:int((x<.5).sum())),n_fall=('shift_Q',lambda x:int((x<0.).sum()))).reset_index())
 assert (t.relative_both>=.9999999).all()and (t.relative_diag>=.9999999).all()
 print(group[['n','bc','paired','angle_paired','relative_diag','relative_both','specimens','n_pass','n_fall']].round(5).to_string(index=False))
 if '--partial' in sys.argv:return
 for x,k in zip([t,l,m,per,group],['whole','links','matrices','specimen','groups']):save(x,'O_'+k+tag)
 if tag:return
 a=group.query('n==76').set_index('bc')
 assert (a.specimens==4).all() and len(a)==3
 b=t.query('n==76 and bc!="window"')
 decision=dict(O1_ventral=bool(a.loc['ventral','paired']<.5),O1_outboard=bool(a.loc['outboard','paired']<.5),O2=bool(a.loc['ventral','n_fall']==4),n_eligible=4,n_cases=len(b),n_decreases=int((b.shift_Q<0).sum()),n_increases_absolute=int((b.relative_both>1.).sum()),min_relative_both=b.relative_both.min(),max_relative_both=b.relative_both.max(),min_relative_diag=b.relative_diag.min(),max_relative_diag=b.relative_diag.max(),max_residual=t.relres.max(),max_reciprocity=t.reciprocity.max(),min_volume=t.volume_ratio.min(),max_volume=t.volume_ratio.max())
 print(decision);write('O_score',decision)
if __name__=='__main__':
 score(read())
 if '--extra'in sys.argv:
  score(read([96]),'_fine')
  score(read([76],.30),'_shift')

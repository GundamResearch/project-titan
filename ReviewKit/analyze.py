from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
def read(name):
 a=pd.read_csv(D/name)
 for k in ['x','y']:a[k]=a[k].round(8)
 assert np.isfinite(a.select_dtypes('number')).all().all()
 return a
def main():
 a=read('solutions.csv');b=read('alternate.csv');raw=read('baseline.csv')
 keys=['case','level','scenario','x','y']
 ix=keys+['s','d']
 both=a.merge(b,on=ix,validate='1:1')
 base=a[a.scenario=='archive'].merge(raw,on=ix,validate='1:1')
 assert len(base)==1764 and len(both)==len(a)==len(b)==26460
 alt=max((both[k+'_U_x']-both[k+'_U_y']).abs().max() for k in ['short','tall'])
 ref=max((base[k+'_U']-base[k+'_U2']/2).abs().max() for k in ['short','tall'])
 print('Max |U - U_alt|, |U - U_reference| in J',alt,ref)
 assert max(alt,ref)<1e-8
 for k in ['short','tall']:
  print(k,'min tension N, max force error N, moment error Nm, angle rad, strain',a[k+'_minT'].min(),*a[[k+'_'+c for c in ['err','em','rad','eps']]].max())
  assert min(a[k+'_minT'])>0 and min(b[k+'_minT'])>0
  assert ((both.short_U_x>both.tall_U_x)==(both.short_U_y>both.tall_U_y)).all()
 a['d_pct']=a[['s','d']].min(axis=1)/10
 a['order']=np.where(a.s==900,'A','B')
 a['margin']=(a.short_U-a.tall_U)*np.where(a.s==900,1,-1)
 a['pct']=100*a.margin/a.short_U
 tbl=a.pivot(index=keys+['d_pct'],columns='order',values=['margin','pct'])
 tbl.columns=['_'.join(c)for c in tbl.columns]
 tbl=tbl.reset_index()
 tbl['min_J']=tbl[['margin_A','margin_B']].min(axis=1)
 tbl['min_pct']=tbl[['pct_A','pct_B']].min(axis=1)
 tbl['target']=tbl.min_J>0
 tbl['opposite']=(tbl.margin_A<0)&(tbl.margin_B<0)
 tbl.to_csv(D/'pairs.csv',index=False)
 report=[]
 for (sc,q),t in tbl.groupby(['scenario','d_pct']):
  assert len(t)==294
  g=t.groupby(['x','y']).min_pct.min()
  v=t.groupby(['case','x','y']).target.nunique()
  report.append(dict(scenario=sc,d_pct=int(q),specified=int(t.target.sum()),opposite=int(t.opposite.sum()),offsets_all=int((g>0).sum()),offsets_1pct=int((g>1).sum()),offsets_5pct=int((g>5).sum()),mesh_disagreement=int((v>1).sum()),closest_J=t[['margin_A','margin_B']].abs().min().min(),worst_pct=t.min_pct.min()))
 rep=pd.DataFrame(report)
 rep.to_csv(D/'counts.csv',index=False)
 print(rep[rep.d_pct==87].to_string(index=False))
 assert rep.closest_J.min()>max(alt,ref)*10
 if (D/'expected.csv').exists():
  pd.testing.assert_frame_equal(rep,pd.read_csv(D/'expected.csv'),rtol=1e-6,atol=1e-8)
 print('Cross-checks passed.')
if __name__=='__main__':main()

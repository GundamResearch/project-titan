"""Summarize within-spine, within-specimen and among-specimen results. No pooled inference."""
from sections import *
from scipy.stats import spearmanr
def get(fn):return pd.read_csv(O/(fn+'.csv'))
def med(g,keys):
 t=g.groupby('m3',as_index=True)[keys].median()
 return t,t.median().to_dict()
def metrics_fe():
 a=get('M3_FE');b=get('M3_controls');g=pd.concat([a,b])
 h=g[(g.n==22)&(g['shift']==0)&(g.root==0)&(g.angle==0)].copy()
 h['best']=1-h.paired_rho
 s=['paired','best','offset','reverse','lower','narrow_paired','broad_paired','shape_aspect']
 t,d=med(h,s)
 t['n']=h.groupby('m3').size()
 t['n_half']=h.paired.lt(.5).groupby(h.m3).sum()
 t['rho_aspect']=[spearmanr(a.shape_aspect,a.paired).statistic for _,a in h.groupby('m3')]
 save(t.reset_index(),'E4_groups')
 p=h.set_index('id')
 out=[]
 for u,w in g.groupby(['n','shift','root','angle']):
  dx=w.set_index('id').paired-p.paired
  row=dict(zip(['n','shift','root','angle'],u))
  row.update(median=med(w,['paired'])[1]['paired'],min_restraint=w.paired.min(),max_restraint=w.paired.max(),median_absdiff=abs(dx).median(),max_absdiff=abs(dx).max(),n_lower=(w.paired<.5).sum())
  out.append(row)
 save(pd.DataFrame(out),'E4_grid')
 loso={str(i):t.drop(index=i).paired.median()for i in t.index}
 d.update(E4=bool(d['paired']<.5),n=int(len(h)),n_half=int((h.paired<.5).sum()),n_best_half=int((h.best<.5).sum()),loso=loso,min_retained=g.retained.min(),max_vol_error=abs(g.volume_ratio-1).max(),min_dominant=g.min_ring_fraction.min(),max_res=g.relres.max(),max_balance=g.equilibrium.max(),max_recip=g.reciprocity.max())
 write('E4_result',d);print(d)
def stretched():
 b=get('M3_stretch');ref=get('M3_FE')
 ix=['n','ratio','adjust'];col=['paired','offset','reverse','lower','upper','aligned15','diverge15','imbalance50','imbalance75','imbalance90','best']
 t=b.groupby(ix+['m3'])[col].median().reset_index()
 save(t,'G_groups')
 s=t.groupby(ix)[col].median().reset_index()
 save(s,'G_summary')
 j=b.query('n==22 and ratio==5.4 and adjust==0').set_index('id')
 native=ref.query('n==22').set_index('id')
 comp=(native.paired-j.paired)
 p=b.query('n==28 and ratio==5.4 and adjust==0').set_index('id')
 ee=abs(j.paired-p.paired)
 d=get('M3_direct')
 e=b.merge(d,on=['id','n','ratio','adjust'],suffixes=('','_direct')).copy()
 assert len(e)==5 and (e.iterative.astype(str)!=e.iterative_direct.astype(str)).all()
 e['err']=abs(e.paired-e.paired_direct)
 keys=[f'C{i}{m}'for i in range(4)for m in range(i,4)]
 x=e[keys].to_numpy();y=e[[k+'_direct'for k in keys]].to_numpy()
 e['cnorm']=np.linalg.norm(x-y,axis=1)/np.linalg.norm(y,axis=1)
 save(e[['id','n','ratio','adjust','paired','paired_direct','err','cnorm','iterative','iterative_direct']],'G_solver')
 t=j.groupby('m3').paired.median()
 r=dict(G1=t.median()<.10,median=t.median(),n_attenuated=int((comp>0).sum()),n=len(comp),max_abs_22_28=ee.max(),median_abs_22_28=ee.median(),max_res=b.relres.max(),max_balance=b.equilibrium.max(),max_recip=b.reciprocity.max(),max_direct_abs=e.err.max(),max_direct_rel=e.cnorm.max(),max_native=comp.max(),min_native=comp.min())
 write('G_result',r);print(r)
if __name__=='__main__':metrics_fe();stretched()

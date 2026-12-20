"""Post-K sensitivity. Full-menu test of a sign change on selected finalists.
This script also checks every exclusion made for gross geometric reasons at n=400.
"""
from movement_search import *
def both(row):
 c,guard=row
 # Geometric admissibility is independent of the allocation for these fixed feet.
 ramp=trial(c,2400,'ramp')
 near=None
 if not guard and max(ramp['low_margin_m'],ramp['high_margin_m'])>=-1.e-8:
  near=trial(c,2400)
 return ramp,near

def present(a,guard):
 out=a.copy()
 if not guard:
  for key in ('low','high'):out[key+'_admit']=out[key+'_raw_ok']
 out['common']=out.low_admit & out.high_admit
 out['paired_J']=(out.high_total_J-out.low_total_J).where(out.common)
 return out

def nominees(a):
 tags=[]
 for k,c in a.groupby(['seed','speed','split']):
  for guard in [True,False]:
   g=present(c,guard)
   for side in ['low','high']:
    for ok in [side+'_admit','common']:
     tags+=list(g[g[ok]].nsmallest(6,side+'_total_J').index)
   tags+=list(g[g.common].nsmallest(5,'paired_J').index)
 return set(tags)

def choose(g):
 dat={}
 q=g[g.common]
 dat.update(low=int(g.low_admit.sum()),high=int(g.high_admit.sum()),common=len(q),paired_min_J=q.paired_J.min(),
  paired_max_J=q.paired_J.max(),paired_more=int((q.paired_J>0).sum()),median_paired_J=q.paired_J.median())
 for rule in ['own','shared']:
  for side in ['low','high']:
   s=g[g['common' if rule=='shared' else side+'_admit']].nsmallest(1,side+'_total_J').iloc[0]
   key=rule+'_'+side
   dat[key+'_J']=s[side+'_total_J']
   dat[key+'_sample']=int(s['sample'])
   dat[key+'_seed']=int(s.seed)
   dat[key+'_other_ok']=bool(s.common)
   dat[key+'_margin_mm']=s[side+'_margin_m']*1.e3
   dat[key+'_mu']=s[side+'_mu']
  dat[rule+'_delta_J']=dat[rule+'_high_J']-dat[rule+'_low_J']
 return dat

def main():
 check()
 src=pd.read_csv(RES/'movement_menu.csv')
 rows=list(c for seed in SEEDS for c in library(seed))
 key=lambda c:(c['seed'],c['sample'],c['speed'])
 ids={key(c):j for j,c in enumerate(rows)}
 src.index=[ids[key(c)]for c in src.to_dict('records')]
 assert src.index.is_unique
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  ramp=[];additional=[];refined=set(src.index)
  start=time.perf_counter()
  out=OUT/'work/movement';out.mkdir(exist_ok=True,parents=True)
  with (out/'movement_ramp.jsonl').open('w',encoding='utf8')as f:
   for i,(r,d) in enumerate(pool.map(both,[(c,j in refined) for j,c in enumerate(rows)],chunksize=4)):
    ramp.append(r)
    f.write(json.dumps(r,default=lambda x:x.item(),allow_nan=False)+'\n')
    if d is not None:additional.append(d)
    if (i+1)%1024==0:print('All K',i+1,'/',len(rows),round(time.perf_counter()-start,2),flush=True);f.flush()
  more=pd.DataFrame(ramp)
  x=more.loc[~more.index.isin(src.index)]
  print('Max under omitted',len(x),x[['low_margin_m','high_margin_m']].max(),len(additional),flush=True)
  missing=x.copy()
  # When both pressure centers fail, no rule can restore admissible contact.
  missing['split']='nearest'
  if additional:
   sup=pd.DataFrame(additional)
   sup.index=[ids[key(c)]for c in additional]
   missing=pd.concat([missing.drop(sup.index),sup]).sort_index()
  near=pd.concat([src,missing]).sort_index()
  assert len(near)==len(more)==12288 and all(near.index==more.index)
  assert max(abs(near.low_margin_m-more.low_margin_m))<1.e-6 and max(abs(near.high_margin_m-more.high_margin_m))<1.e-6
  csvout(more,RES/'movement_ramp.csv')
  all0=pd.concat([near,more],ignore_index=True)
  sel=sorted(nominees(all0))
  ids1=sel
  task=[(rows[i%len(rows)],n,'ramp'if i>=len(rows) else 'nearest')for n in [4800,9600,19200]for i in sel]
  fresh=run(pool,task,'movement_choice_refine',2)
 stats=[]
 changes=[]
 for n in (2400,4800,9600,19200):
  if n==2400:a=all0
  else:
   b=fresh.loc[fresh.n==n].copy()
   b.index=ids1
   a=pd.concat([all0.drop(ids1),b]).sort_index()
   assert len(a)==24576
   for s in ['low','high']:
    for field in ['admit','raw_ok']:
     v=s+'_'+field
     changes.append(dict(n=n,side=s,test=field,flips=int((a[v]!=all0[v]).sum())))
  for guard in [True,False]:
   u=present(a,guard)
   for (split,speed),g in u.groupby(['split','speed']):
    for seed,s in list(g.groupby('seed'))+[(0,g)]:
     row=choose(s)
     for rule in ['own','shared']:
      for side in ['low','high']:
       p=rule+'_'+side
       j=ids[row[p+'_seed'],row[p+'_sample'],speed]+(12288 if split=='ramp' else 0)
       assert j in ids1,(n,guard,j)
     stats.append(dict(seed=seed,speed=speed,n=n,split=split,guard=guard,candidates=len(s))|row)
 a=pd.DataFrame(stats)
 csvout(a,RES/'movement_choice.csv')
 v=a.query('n==19200')
 print(v.query('guard or seed==0')[['speed','seed','split','guard','common','paired_min_J','own_delta_J','shared_delta_J']].round(2).to_string(index=False))
 u=a.query('n==9600').merge(v,on=['seed','speed','split','guard'],suffixes=['_a','_b'])
 score=dict(omitted_rechecked=len(x),omission_margin_max_m=x[['low_margin_m','high_margin_m']].max().max(),any_geometric_admissions_after_screen=len(additional),refined_pairs=len(sel),
  n_audit=19200,max_change_own_J=abs(u.own_delta_J_a-u.own_delta_J_b).max(),
  max_change_shared_J=abs(u.shared_delta_J_a-u.shared_delta_J_b).max(),
  min_paired_J=v.paired_min_J.min(),flips=changes)
 save_json(RES/'movement_choice_score.json',score)
 print(score)
if __name__=='__main__':main()
"""Run and score the discrete K movement search with guarded out-of-menu checks."""
from movement import *
from pathlib import Path

def check():
 d=ROOT/'history/freeze_v12';f=d/'LOCK.json'
 assert digest(f)=='76fbaaeccf66d4c009b5b2a7e6edc6f69b7b7db2cb9115f3a3491837e82e0321'
 for file,h in read_json(f)['files'].items():
  assert digest(d/file)==h and digest(ROOT/file)==h,file

def worker(task):return trial(*task)

def run(pool,items,name,chunk=3):
 # Use isolated, local JSON. The checkpoint is never used by a new replay.
 tmp=OUT/'work/movement';tmp.mkdir(parents=True,exist_ok=True)
 fp=tmp/(name+'.jsonl')
 out=[];start=time.monotonic()
 def to_number(x):return x.item()
 with fp.open('w',encoding='utf8')as f:
  for i,r in enumerate(pool.map(worker,items,chunksize=chunk)):
   out.append(r);f.write(json.dumps(r,ensure_ascii=True,default=to_number,allow_nan=False)+'\n')
   if (i+1)%max(60,len(items)//12)==0 or i+1==len(items):
    f.flush()
    print(name,i+1,'/',len(items),'%.1f s'%(time.monotonic()-start),flush=True)
 a=pd.DataFrame(out)
 order=KEYS+METRICS+['n','split']
 a=a[order+sorted(set(a)-set(order))]
 csvout(a,RES/(name+'.csv'))
 return a

def rank(g):
 winners={}
 for scope in ['common','own']:
  for side in ['low','high']:
   sub=g[g.common if scope=='common' else g[side+'_admit']]
   assert len(sub)
   w=sub.nsmallest(1,side+'_total_J').iloc[0]
   winners[scope+'_'+side+'_J']=w[side+'_total_J']
   winners[scope+'_'+side+'_id']=int(w['sample'])
  winners[scope+'_delta_J']=winners[scope+'_high_J']-winners[scope+'_low_J']
 for key in ['low','high']:
  winners['best_'+key+'_exclusive']=not bool(g.loc[g['sample']==winners['own_'+key+'_id'],'common'].item())
 return winners

def summary(a):
 rows=[]
 for (seed,vel,n,split),g in a.groupby(['seed','speed','n','split'],sort=True):
  q=g[g.common]
  r=dict(seed=int(seed),speed=vel,n=int(n),split=split,rows=len(g),paired=int(g.common.sum()),
   low=int(g.low_admit.sum()),high=int(g.high_admit.sum()),high_only=int((g.high_admit&~g.low_admit).sum()),
   low_only=int((g.low_admit&~g.high_admit).sum()),fraction_more=(q.paired_J>0).mean(),median_J=q.paired_J.median(),
   min_J=q.paired_J.min(),max_J=q.paired_J.max(),under_zero=int((q.paired_J<0).sum()))
  if len(q):r.update(rank(g))
  rows.append(r)
 return pd.DataFrame(rows)

def shortlist(d):
 sel=[]
 for k,g in d.groupby(['seed','speed'],sort=True):
  pieces=[g[g.common].nsmallest(8,'paired_J'),g[g.common].nlargest(8,'paired_J')]
  for side in ['low','high']:
   for ok in ['common',side+'_admit']:pieces.append(g[g[ok]].nsmallest(8,side+'_total_J'))
  sel+=sorted(set(pd.concat(pieces).index))
 return sel

def score(a,s,r,control):
 # The candidate subset at each refinement is identified by the saved sample IDs.
 cols=['seed','speed','sample']
 u=summary(a)
 short=summary(s)
 csvout(short,RES/'movement_finalists.csv')
 minout=[u]
 for speed_n in [4800,9600]:
  h=s[(s.n==speed_n)&(s.split=='nearest')]
  # Update precisely the candidates that were recomputed, retaining the other 2400-time results.
  x=a.set_index(cols);x=x.loc[~x.index.isin(h.set_index(cols).index)]
  rem=pd.concat([x.reset_index(),h]);rem['n']=speed_n
  minout.append(summary(rem))
 q=pd.concat(minout,ignore_index=True)
 csvout(q,RES/'movement_best.csv')
 p=summary(r)
 csvout(p,RES/'movement_screen_summary.csv')
 print(q.query('n==2400')[['seed','speed','low','high','paired','fraction_more','min_J','max_J','common_delta_J','own_delta_J']].round(3).to_string(index=False))
 print(q.query('n==9600')[['seed','speed','common_delta_J','own_delta_J','own_high_id','own_low_id','best_high_exclusive']].round(3).to_string(index=False))
 k3=[];k4=[]
 for t in (2400,4800,9600):
  k3.append(bool(q.query('speed==2.05 and n==@t').own_delta_J.min()>0))
  k4.append(bool(q.query('speed==1.8 and n==@t').own_delta_J.min()<0))
 h=s.query("n==9600 and split=='nearest'")
 diff=h.merge(a,on=cols,suffixes=['_new',''],validate='one_to_one')
 e=s.query("n==4800 and split=='nearest'").merge(h,on=cols,suffixes=['','_new'],validate='one_to_one')
 change=lambda df:sum(int((df[k]!=df[k+'_new']).sum())for k in ['low_admit','high_admit'])
 keys=['own_high_id','own_low_id','common_high_id','common_low_id']
 i0=q.query('n==2400')[keys].to_numpy()
 i1=q.query('n==9600')[keys].to_numpy()
 z=u[u.speed==1.8]
 scores=dict(K1=bool((z.high>z.low).all()),K2=bool(u.fraction_more.min()>=.90),
  K3=k3[0] if len(set(k3))==1 else None,K4=k4[0] if len(set(k4))==1 else None,
  K3_sequence=k3,K4_sequence=k4,
  sampled_omissions=len(control),any_eligible_in_omitted=int((control.low_admit|control.high_admit).sum()),
  n_400_screen=len(r),n_2400_refined=len(a),admitted_common=int(u.paired.sum()),n_shortlist=len(h),
  max_paired_2400_9600_J=abs(diff.paired_J-diff.paired_J_new).max(),max_paired_4800_9600_J=abs(e.paired_J-e.paired_J_new).max(),
  changed_admission_2400_9600=change(diff),changed_admission_4800_9600=change(e),
  winner_changes=int((i0!=i1).sum()),max_new_balance=h[['low_balance','high_balance']].max().max(),
  positive_in_paired=int((a.paired_J>0).sum()),max_missed_margin_m=max(control.low_margin_m.max(),control.high_margin_m.max()))
 save_json(RES/'movement_score.json',scores);print(scores)

def main():
 check()
 rows=[c for seed in SEEDS for c in library(seed)]
 assert len(rows)==12288 and len(set((c['seed'],c['sample'],c['speed'])for c in rows))==len(rows)
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  coarse=run(pool,[(c,400)for c in rows],'movement_screen',8)
  omit=(coarse[['low_margin_m','high_margin_m']].max(1)<-.010)|(coarse[['low_reach_m','high_reach_m']].max(1)<0)
  select0=coarse[omit].groupby(['seed','speed'],sort=True).head(16).index
  select=sorted(set(coarse[~omit].index).union(select0))
  fine=run(pool,[(rows[i],2400)for i in select],'movement_menu',3)
  fine.index=select
  best=shortlist(fine)
  tasks=[(rows[i],n,split)for i in best for n,split in [(4800,'nearest'),(9600,'nearest'),(9600,'ramp')]]
  finalists=run(pool,tasks,'movement_refinement',1)
 score(fine,finalists,coarse,fine.loc[select0])
if __name__=='__main__':main()
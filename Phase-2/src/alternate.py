"""Independent sparse direct solution for matched counterfactuals, including difficult cases."""
from stretch import *
def main():
 pids=[1,7,13,17,25]
 s=windows().query("id in @pids")
 # One per taxon, refactor identical inputs using the alternate direct solver.
 c=[(t,n,5.4,0) for n in [16] for t in s.index]
 d=OUT/'work/stages_altsolve';d.mkdir(parents=True,exist_ok=True)
 def path(t):return d/('_'.join(map(str,t))+'.json')
 with ProcessPoolExecutor(3)as ex:
  jobs={ex.submit(simulate,t,False if windows().loc[t[0]].id in (7,13) else "chol"):t for t in c if not path(t).exists()}
  for f in as_completed(jobs):
   t=jobs[f]
   try:a=f.result()
   except Exception as e:
    print('fail',t,str(e)[:130]);continue
   path(t).write_text(json.dumps(a,default=lambda o:o.item()),encoding='utf8')
 a=pd.DataFrame([json.loads(path(t).read_bytes())for t in c])
 save(a,'M3_direct')
if __name__=='__main__':main()

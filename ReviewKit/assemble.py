"""Rebuild projected response from geometry alone. No reads of archived FE solutions until comparison."""
import json,itertools,os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from brick import Bar,evaluate_bar
D=Path(__file__).resolve().parent
def fe(item):
 h,a,w,s,n=item[0]
 levels=sorted(item[1])
 c,stats=evaluate_bar(Bar(0.,0.,h,a,w,s),n,len(levels),[(p-.1,p+.1)for p in levels])
 return item[0],(levels,c)
def task(b,n):return (*[round(k,10) for k in (b.h,b.a,b.w,b.slope)],n)
def build():
 geom=json.loads((D/'geometry.json').read_text())
 g={k:[Bar(**b) for b in v['bars']] for k,v in geom.items()}
 jobs=defaultdict(set)
 groups=[]
 for tag,n,q,f,order in itertools.product(('all','focal'),range(3),(870,880,890),range(2),range(2)):
  s,d=(900,q) if order==0 else (q,900)
  h=[(.9,.9),(.9,.9),(s/1000,d/1000)]+[(i/10,i/10) for i in range(9,0,-1)]
  k=tag+str(f)
  for i,(l,r) in enumerate(h):
   jobs[task(g[k][i],n)].add(l);jobs[task(g[k][i+1],n)].add(r)
  groups.append((k,tag,n,s,d,f,h))
 with ProcessPoolExecutor(4) as pool:op=dict(pool.map(fe,jobs.items()))
 out={}
 for k,tag,n,s,d,f,h in groups:
  axes=np.array(geom[k]['axes']);m=np.array(geom[k]['moments'])
  bars=g[k];high=g[tag+'1']
  B=np.zeros((48,48));loc=[]
  for i,bar in enumerate(bars):
   levels,C=op[task(bar,n)]
   a=[];b=[]
   if i>0:a.extend([4*i-2,4*i-1]);j=levels.index(h[i-1][1])*4;b.extend([j,j+1])
   if i<12:a.extend([4*i,4*i+1]);j=levels.index(h[i][0])*4;b.extend([j+2,j+3])
   B[np.ix_(a,a)]=C[np.ix_(b,b)]
  x=np.array([bars[i].at(l,1)for i,(l,r) in enumerate(h)])-axes
  y=np.array([bars[i+1].at(r,-1)for i,(l,r) in enumerate(h)])-axes
  b=540000*np.array([np.linalg.norm(l.at(.9,1)-r.at(.9,-1))for l,r in zip(high,high[1:])])
  V=b.copy()
  weights=(m*((y-x)**2).sum(axis=1)/(x[:,1]*y[:,0]-x[:,0]*y[:,1]))[3:]
  V[3:]=weights*sum(V[3:])/sum(weights)
  for label,value in zip('xyvmcb',[x,y,V,m,B,b]):out[f'{tag}_{n}_{s}_{d}_{f}_{label}']=value
 np.savez_compressed(D/'rebuilt.npz',**out)
 with np.load(D/'states.npz') as ref:
  assert set(ref.files)==set(out)
  err=max(np.linalg.norm(ref[k]-a)/np.linalg.norm(ref[k]) for k,a in out.items())
  print(len(jobs),'operators',len(groups),'states, max relative array error',err)
  assert err<1e-9
if __name__=='__main__':build()

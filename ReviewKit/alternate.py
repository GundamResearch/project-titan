"""Secondary formulation using the submitted chord equations. Includes post hoc controls."""
import os,sys
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import csv,numpy as np,itertools
from concurrent.futures import ProcessPoolExecutor
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
import chord
def setup():
 global pack
 with np.load((D/'rebuilt.npz' if (D/'rebuilt.npz').exists() else D/'states.npz')) as f:pack=dict(f)
def go(key):
 case,n,s,d,sc=key
 z=[]
 for f in (0,1):
  stem=f'{case}_{n}_{s}_{d}_{f}_'
  p,q,E,V,M=[pack[stem+v].copy()for v in 'xycvm']
  if sc=='half_C':E/=2
  if sc=='double_C':E*=2
  if sc in ('gap','common_gap','split_common_gap','none_common_gap'):V=pack[stem+'b']
  if f:
   if 'common' in sc:M=pack[stem[:-2]+'0_m']
   if sc=='minus2':M*=0.98
   if sc=='plus2':M*=1.02
  for i in range(1,10):
   if sc in ('none','none_common_gap') or (i>1 and sc=='only_D1') or (i==1 and sc in ('D1_split','split_common_gap')):
    b=8+4*i
    E[b-2:b,b:b+2]=0;E[b:b+2,b-2:b]=0
  z.append((p,q,V,M,np.linalg.cholesky(E)))
 ans=[]
 h=1000/134.34
 for dx,dy in itertools.product([-h,-3.,-1.,0.,1.,3.,h],repeat=2):
  vals=[]
  for p,q,V,M,C in z:
   L=p.copy();R=q.copy()
   if sc!='sacral_axis': L[2]-=np.array([dx,dy])/(1000 if sc=='dorsal_axis' else 2000)
   if sc!='dorsal_axis': R[2]+=np.array([dx,dy])/(1000 if sc=='sacral_axis' else 2000)
   r=chord.solve((L,R,np.linalg.norm(R-L,axis=1),V,M,C))
   vals.extend([r['U2']/2,r['minT'],r['max_moment'],r['max_gap']])
  ans.append([*key,dx,dy,*vals])
 return ans
if __name__=='__main__':
 controls=['archive','common','gap','common_gap','sacral_axis','dorsal_axis','minus2','plus2','D1_split','none','only_D1','split_common_gap','none_common_gap','half_C','double_C']
 keys=[(c,n,s,d,sc) for sc in controls for c in ('all','focal') for n in range(3) for q in (870,880,890) for s,d in [(q,900),(900,q)]]
 with ProcessPoolExecutor(8,initializer=setup) as pool,open(D/'alternate.csv','w',newline='') as file:
  out=csv.writer(file);out.writerow(['case','level','s','d','scenario','x','y']+[k+'_'+v for k in ['short','tall'] for v in ['U','minT','moment','gap']])
  for i,b in enumerate(pool.map(go,keys)):
   out.writerows(b)
   if i%36==35:print(keys[i][-1],flush=True)




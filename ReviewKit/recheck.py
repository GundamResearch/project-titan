"""Independent implementation in physical endpoint coordinates. SI. Run after inputs.py."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[key]='1'
import numpy as np, csv,itertools
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
D=Path(__file__).resolve().parent
def init():
 global data
 with np.load((D/'rebuilt.npz' if (D/'rebuilt.npz').exists() else D/'states.npz')) as F: data={k:F[k] for k in F}
rot90=np.array([[0.,-1.],[1.,0.]])
I=np.eye(2)
ix=np.arange(48).reshape(12,4)
def equilibrium(x,y,K,V,m):
 # Solve K u - applied band forces = 0 and moment reactions minus applied moments = 0.
 length=np.linalg.norm(y-x,axis=1)
 arm=(x[:,1]*y[:,0]-x[:,0]*y[:,1])/length
 assert arm.min()>0
 k=V/length**2
 z=np.zeros(58)
 for it in range(16):
  t=np.r_[0.,0.,z[48:]]
  R=np.cos(t)[:,None,None]*I+np.sin(t)[:,None,None]*rot90
  u=z[:48].reshape(12,4)
  a=(R@(x+u[:,:2])[:,:,None])[:,:,0]
  w=y+u[:,2:]-a
  dist=np.linalg.norm(w,axis=1)
  e=w/dist[:,None]
  tension=k*(dist-length)
  traction=e*tension[:,None]
  # Differentiate the in-plane end separation with respect to physical displacements and angles.
  B=np.zeros((12,2,58))
  for i in range(2):
   B[np.arange(12),i,ix[:,2+i]]=1
   for j in range(2):B[np.arange(12),i,ix[:,j]]=-R[:,i,j]
  B[np.arange(2,12),:,np.arange(48,58)]=a[2:]@rot90
  F=B.reshape(24,58).T@traction.ravel()
  F[:48]+=K@z[:48]
  F[48:]-=m[2:]
  err=max(abs(F[:48]));em=max(abs(F[48:]))
  c=tension/dist
  tangent=c[:,None,None]*I+(k-c)[:,None,None]*e[:,:,None]*e[:,None,:]
  H=B.reshape(24,58).T@(tangent@B).reshape(24,58)
  H[:48,:48]+=K
  H[48:,48:]+=np.diag((a*traction).sum(axis=1)[2:])
  mix=np.einsum('ni,nij->nj',traction,-R@rot90)
  for j in range(2):
   H[np.arange(48,58),ix[2:,j]]+=mix[2:,j]
   H[ix[2:,j],np.arange(48,58)]+=mix[2:,j]
  if err<1e-6 and em<1e-6 and it:
   np.linalg.cholesky(H)
   E=(z[:48]@K@z[:48]+tension@(dist-length))*.5
   return E,tension.min(),err,em,max(abs(t)),max(tension*length/V)
  z-=np.linalg.solve(H,F)
 return [np.nan]*6
scenarios=['archive','common','gap','common_gap','sacral_axis','dorsal_axis','minus2','plus2','D1_split','none','only_D1','split_common_gap','none_common_gap','half_C','double_C']
offsets=(-1000/134.34,-3,-1,0,1,3,1000/134.34)
def worker(case):
 tag,n,s,d,sc=case
 matrices=[]
 for f in [0,1]:
  x,y,v,m,C,b=[data[f'{tag}_{n}_{s}_{d}_{f}_{k}'].copy() for k in 'xyvmcb']
  if sc in ('half_C','double_C'):C*=0.5 if sc=='half_C' else 2
  for j in range(1,10):
   if sc in ('none','none_common_gap') or (sc in ('D1_split','split_common_gap') and j==1) or (sc=='only_D1' and j>1):
    t=8+4*j
    C[t-2:t,t:t+2]=0;C[t:t+2,t-2:t]=0
  if 'gap' in sc:v=b
  if f and 'common' in sc:m=matrices[0][-1]
  if f and sc in ('minus2','plus2'):m*=.98 if sc=='minus2' else 1.02
  matrices.append((x,y,np.linalg.inv(C),v,m))
 out=[]
 for dx,dy in itertools.product(offsets,repeat=2):
  result=[]
  for x,y,K,v,m in matrices:
   a=x.copy();b=y.copy();shift=np.array([dx,dy])*.001
   alpha={'sacral_axis':0,'dorsal_axis':1}.get(sc,.5)
   a[2]-=shift*alpha;b[2]+=shift*(1-alpha)
   result.extend(equilibrium(a,b,K,v,m))
  out.append([*case,dx,dy,*result])
 return out
if __name__=='__main__':
 tasks=[(tag,n,s,d,sc) for sc in scenarios for tag in ['all','focal'] for n in (1,0,2) for q in (890,880,870) for s,d in [(900,q),(q,900)]]
 with ProcessPoolExecutor(8,initializer=init) as pool,open(D/'solutions.csv','w',newline='') as file:
  c=csv.writer(file);c.writerow(['case','level','s','d','scenario','x','y']+[name+'_'+k for name in ['short','tall'] for k in ['U','minT','err','em','rad','eps']])
  for i,rows in enumerate(pool.map(worker,tasks)):
   c.writerows(rows)
   if i%36==35:print(tasks[i][-1],(i+1)*49,flush=True)




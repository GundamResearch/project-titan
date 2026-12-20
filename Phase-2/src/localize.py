"""Which single gaps can reverse the paired comparison when other attachments stay high?"""
from allocation import *
from math import comb
from itertools import permutations
from concurrent.futures import ProcessPoolExecutor
numbers=np.arange(512)
bits=1<<np.arange(9)
free=(numbers[:,None]&bits)>0
def one_position(Q):
 m=len(Q)//9
 d=Q.diagonal().reshape(9,m)
 cost=np.broadcast_to(d[0],(512,m)).copy()
 cost[~free[:,0],:-1]=inf
 for i in range(1,9):
  E=2*Q[(i-1)*m:i*m,i*m:(i+1)*m]
  cost=d[i]+(cost[:,:,None]+E[None,:,:]).min(1)
  cost[~free[:,i],:-1]=inf
 ans=cost.min(1)
 assert np.isclose(ans[511],dp(Q)[0])
 return ans
def distributed(d):
 m=len(d['Q'])//9
 ans=[]
 for case in free:
  alpha=np.repeat(case[:,None],m,axis=1);alpha[:,-1]=True
  u,x,gap,_=continuous(d['Q'],alpha)
  ans.append(u)
 return np.array(ans)
def values(w):
 sh=[]
 for j,b in enumerate(bits):
  ids=numbers[~free[:,j]]
  n=free[ids].sum(1)
  mass=np.array([1./(9*comb(8,t))for t in n])
  delta=w[ids]-w[ids+b]
  assert np.isclose(mass.sum(),1.)and delta.min()>-1.e-9
  sh.append(delta@mass)
 assert abs(sum(sh)-(w[0]-w[-1]))<1.e-8
 return np.array(sh)
def check_all(w):
 # Independent average over all 362880 orderings.
 p=np.array(list(permutations(range(9))),dtype='i')
 steps=np.cumsum(1<<p,axis=1)
 s=w[np.column_stack([np.zeros(len(steps),int),steps])]
 drop=s[:,:-1]-s[:,1:]
 return np.array([np.mean(drop[p==i])for i in range(9)])
def evaluate(job):
 name,u,v,kind=job
 def calc(d):return one_position(d['Q'])if kind=='one'else distributed(d)
 a,b=calc(u),calc(v)
 ratio=a/b
 A=values(a);B=values(b)
 ia=A.sum();ib=B.sum()
 w=A/ia if ia>1.e-10 else A*0
 x=B/ib if ib>1.e-10 else B*0
 key=511-bits
 cor=0.
 if name=='reference':
  cor=max(abs(A-check_all(a)).max(),abs(B-check_all(b)).max())
  assert cor<1.e-10
 cases=pd.DataFrame(dict(subset=numbers,movable=free.sum(1),short=a,high=b,G=ratio))
 cases['design']=name;cases['kind']=kind
 table=pd.DataFrame(dict(gap=np.arange(1,10),short_effect=A,high_effect=B,short_share=w,high_share=x,
    only_gain=ratio[bits],without_gain=ratio[key],only_high_saving=b[0]-b[bits],without_high_loss=b[key]-b[-1]))
 table['design']=name;table['kind']=kind
 e=ratio[0]<1 and ratio[-1]>1
 result=dict(design=name,kind=kind,G0=ratio[0],Gfull=ratio[-1],first=ratio[1],first_pair=ratio[3],except_first=ratio[510],except_both=ratio[508],
    G1=bool(ratio[1]>1.)if ratio[0]<1 else None,G2=bool(ratio[510]<1)if e else None,G3=int(B.argmax())==0,G4=bool(x[:2].sum()>=2./3),
    high_first=x[0],high_first_pair=x[:2].sum(),high_peak=B.argmax()+1,short_peak=A.argmax()+1,positive=int((ratio>1.).sum()),
    with1=int((ratio[free[:,0]]>1).sum()),without1=int((ratio[~free[:,0]]>1).sum()),max_without1=ratio[~free[:,0]].max(),min_with1=ratio[free[:,0]].min(),minG=ratio.min(),maxG=ratio.max(),order_error=cor)
 print(name,kind,np.round([result[q]for q in ['G0','Gfull','first','except_first','high_first_pair']],4),flush=True)
 return result,table,cases
def setupjobs():
 q=build(schedules())
 for j,n,m in schedules():
  if n!=1:continue
  a,b=[system(j,n,f,m,q)for f in (.4,1.)]
  budget=EA*b['L'][:,-1]
  def pair(name,grid=None,c=1.,w=1.,mass='common'):
   h=grid if grid is not None else candidate(m)
   return (name,fixed(a,h,budget,c,1.,w),fixed(b if mass=='common'else apply_mass(b,mass),h,budget,c,1.,w))
  if m==33:
   yield (*pair('resolution33'),'one')
  elif j>0:
   for k in ['one','split']:yield (*pair('frame'+str(j)),k)
  else:
   for k in ['one','split']:yield (*pair('reference'),k)
   for st in [.4,.5,.7,.8]:
    h=candidate(m)
    for k in (['one','split']if st in (.5,.8)else ['one']):yield (*pair('floor'+str(st),h[h>=st-.00001]),k)
   for c in [0.,.5,.9]:yield (*pair('interaction'+str(c),c=c),'one')
   for w in [.25,.5,2.,4.]:yield (*pair('material'+str(w),w=w),'one')
   for z in ['native_light','equal_light','native_heavy','equal_heavy']:yield (*pair(z,mass=z),'one')
def main():
 todo=list(setupjobs())
 with ProcessPoolExecutor(int(os.getenv('TITAN_JOBS',4)))as pool:out=list(pool.map(evaluate,todo))
 for i,n in enumerate(['summary','effects','subsets']):
  a=[v[i]for v in out]
  save(pd.DataFrame(a)if i==0 else pd.concat(a),'gap_'+n)
if __name__=='__main__':main()

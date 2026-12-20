"""Exact certificate of a sufficient uniform ceiling, and a larger uniform witness."""
from passive_certificate import prepare,F,ceil,local,DEST
from itertools import product
import json
def uniform(z,u):
 # For common k the MAJORANT on each complete layout is convex in k, so
 # bound the maximum over k by the two endpoints of the scalar interval.
 M,D,s,h,ix=z
 best={(0,len(s[0][0])-1):(0,())}
 for j in range(9):
  v={};K=u/(M[j]**2*D);a,b=K.numerator,K.denominator
  for l,r,t in product(*ix[j:j+3]):
   _,x,d=local(s,j,l,r,t);_,y,_=local(h,j,l,r,t)
   e=b+a*d
   p=ceil(a*(y*y*e-x*x*b),b*e)
   score,path=best[l,r]
   v[r,t]=max(v.get((r,t),(-10**100,())),(score+x-y+p,path+(r,)))
  best=v
 y,w=max(best.values())
 return F(y,D),w
def equilibrium(z,k,w):
 # Direct exact symmetric tridiagonal solve for a single shared layout.
 M,D,s,h,ix=z
 def compute(g):
  n,e,_=g
  b=[a*a/k*D for a in M]
  diag=[r[x]+t for r,x,t in zip(n,w,b)]
  terms=[t[a][h]for t,a,h in zip(e,w,w[1:])]
  diagonal=diag.copy();v=b.copy()
  for i,t in enumerate(terms,1):
   d=t/diagonal[i-1]
   diagonal[i]-=d*t;v[i]-=d*v[i-1]
  X=[]
  for i in reversed(range(9)):
   X.insert(0,(v[i]-(terms[i]*X[0] if i<8 else 0))/diagonal[i])
  assert min(X)>0 and min(diagonal)>0
  for i in range(9):
   assert diag[i]*X[i]+(terms[i-1]*X[i-1]if i else 0)+(terms[i]*X[i+1]if i<8 else 0)==b[i]
  return sum(a*(1-x)for a,x in zip(b,X))/D
 return compute(s)-compute(h)
def run(out=DEST):
 a=[]
 for m in [17,33]:
  z=prepare(1,m)
  start,w=uniform(z,0)
  upper,w=uniform(z,30000)
  layout=tuple(i*((m-1)//16)for i in [16,12,10,10,9,9,8,7,0])
  delta=equilibrium(z,60000,layout)
  assert max(start,upper)<0<delta
  a.append(dict(grid=m,uniform_ceiling=30000,baseline_J=float(start),upper_J=float(upper),witness_ceiling=60000,witness=layout,delta_J=float(delta),upper_exact=str(upper),delta_exact=str(delta)))
  print(m,float(upper),float(delta))
 out.mkdir(parents=True,exist_ok=True)
 (out/'uniform_exact.json').write_text(json.dumps(a,indent=2),encoding='utf8')
 return a
if __name__=='__main__':run()


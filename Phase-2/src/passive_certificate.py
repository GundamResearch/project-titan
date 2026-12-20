"""Exact-arithmetic bounds for a family of nine passive parallel supports.
Independent of parallel.py, SciPy and all FE assembly. Only NumPy is needed for NPZ.
The inputs are binary64 work coefficients and the decimal moment ledger.
The proof concerns this finite family and these numerical inputs only.
"""
from pathlib import Path
import csv,os,itertools,sys,json
from fractions import Fraction as F
import numpy as np
R=Path(__file__).resolve().parents[1]
O=Path(os.environ.get('TITAN_OUT',str(R)))
DEST=O/'robust'
def ceil(a,b=1):return -((-a)//b)
def prepare(n,m):
 with np.load(O/'extension/layout_costs.npz')as z:
  q=[z[f'f0_n{n}_m{m}_{suffix}']for suffix in ('short','high')]
 with open(O/'results/post_geometry.csv','r',encoding='utf8')as f:
  M=[F(t['moment_next_Nm'])/50 for t in list(csv.DictReader(f))[1:-1]]
 assert len(M)==9 and all(a>0 for a in M)
 # One common power of two absorbs all coefficients AND symmetrization.
 D=2*max(float(a).as_integer_ratio()[1]for g in q for a in g.flat)
 def exact(y):
  p,r=float(y).as_integer_ratio();assert D%(2*r)==0
  return p*(D//(2*r))
 def integerize(g):
  for i in range(9):
   for j in range(9):
    if abs(i-j)>1:assert not g[i*m:(i+1)*m,j*m:(j+1)*m].any()
  assert np.isfinite(g).all()
  node=[[2*exact(g[i*m+x,i*m+x])for x in range(m)]for i in range(9)]
  link=[[[exact(g[i*m+x,(i+1)*m+y])+exact(g[(i+1)*m+y,i*m+x])for y in range(m)]for x in range(m)]for i in range(8)]
  assert all(y<=0 for a in link for x in a for y in x)
  # Interval lower bound on all LDL pivots via a scalar recursion ending at a given option.
  p=node[0];lo=min(p)
  for i,edge in enumerate(link):
   p=[node[i+1][y]-max(ceil(row[y]**2,t)for t,row in zip(p,edge))for y in range(m)]
   lo=min(lo,min(p))
  assert lo>0
  return node,link,lo
 s,h=map(integerize,q)
 ix=[[0],[m-1]]+[list(range(m))for i in range(8)]+[[0]]
 return M,D,s,h,ix
def local(g,i,l,r,t):
 n,e,_=g;d=n[i][r]
 w=(e[i-1][l][r] if i else 0)+(e[i][r][t]if i<8 else 0)
 return d,d+w,d-w
def endcap(A,B,p):
 # For an end gap eliminate the angular support exactly at stiffness p.
 # The derivative of the reduction difference has one sign-determining linear factor.
 x,u,_=A;y,w,_=B
 val=lambda t:t*(F(w*w,1)/(1+t*y)-F(u*u,1)/(1+t*x))
 k=abs(u)*y-abs(w)*x
 z=F(abs(w)-abs(u),k)if k else -1
 return max(F(0),val(p),val(z) if 0<z<p else F(0))
def limits(g,i,l,r,t,p):
 n,e,_=g
 a,u,d=local(g,i,l,r,t)
 if i==1:x=0;j=l;edge=e[0][l][r]
 elif i==7:x=8;j=t;edge=e[7][r][t]
 else:return u*u,u*u,d
 # The endpoint has just one neighbor. The absolute row sum for this
 # interior DOF can only fall as its positive diagonal is reduced.
 alpha=n[x][j];v=alpha+edge
 w=F(u)-edge*p[x]*v/(1+p[x]*alpha)
 return min(w*w,u*u)if w*u>0 else 0,max(w*w,u*u),d
def tables(z,U):
 M,D,s,h,ix=z
 p=[U/(a*a*D)for a in M]
 for i in range(9):
  layer={}
  for l,r,t in itertools.product(*ix[i:i+3]):
   A=local(s,i,l,r,t);B=local(h,i,l,r,t)
   if i in [0,8]:inc=endcap(A,B,p[i])
   else:
    # For the reduced interior, bound the high reduction from above with
    # zero compliance, and the short reduction from below with a diagonal
    # majorant using absolute row sums BEFORE the end updates. The resulting
    # convex scalar function attains its maximum at 0 or the stiffness cap.
    ls,_,d=limits(s,i,l,r,t,p);_,uh,_=limits(h,i,l,r,t,p)
    # Exact integer shortcut for the five interior nodes not adjacent to an end.
    if 2<=i<=6:
     a,b=p[i].numerator,p[i].denominator
     num=b+a*d
     inc=max(0,ceil(a*(uh*num-ls*b),b*num))
    else:inc=max(F(0),p[i]*(uh-ls/(1+p[i]*d)))
   layer[l,r,t]=A[1]-B[1]+int(ceil(inc))
  yield layer
def bound(z,U):
 # Reverse max-sum with a two-index state. Upward rounding of each summand
 # costs strictly less than 1/D, where D is the input denominator.
 M,D,s,h,ix=z
 v={(r,0):(0,())for r in ix[-2]}
 for i,c in reversed(list(enumerate(tables(z,U)))):
  a={}
  for (l,r,t),y in c.items():
   b,path=v[r,t]
   val=(b+y,(r,)+path)
   if (l,r)not in a or val>a[l,r]:a[l,r]=val
  v=a
 val,w=max(v.values())
 return F(val,D),w
def witness(z,U,w):
 # Plug in ONE complete layout with both end supports at U and all other
 # supports absent. Solve by exact scalar partitions in fractional moments.
 M,D,s,h,ix=z
 assert len(w)==9 and all(a in l for a,l in zip(w,ix[1:-1]))
 def calc(g):
  n,e,_=g
  W=F(sum(n[i][k]for i,k in enumerate(w))+2*sum(mat[a][b]for mat,a,b in zip(e,w,w[1:])))
  for i,k in [(0,e[0][w[0]][w[1]]),(8,e[7][w[7]][w[8]])]:
   a=n[i][w[i]];b=a+k
   p=U/(M[i]**2*D);W-=p*b*b/(1+p*a)
   assert (1-p*k)/(1+p*a)>0
  return W/D
 a,b=calc(s),calc(h)
 return a-b,a,b
def only_one(z,Klo,Khi):
 # For each assigned triple about a given spring, other choices affect only
 # the baseline. Maximize that baseline over both tails by integer pair DP.
 M,D,s,h,ix=z
 n=[[a-b for a,b in zip(l,r)]for l,r in zip(s[0],h[0])]
 edges=[[[2*(x-y)for x,y in zip(a,b)]for a,b in zip(c,d)]for c,d in zip(s[1],h[1])]
 left=[{r:n[0][r]for r in ix[1]}]
 for i in range(1,9):
  left.append({r:n[i][r]+max(val+edges[i-1][l][r]for l,val in left[-1].items())for r in ix[i+1]})
 right=[{r:n[8][r]for r in ix[9]}]
 for i in range(7,-1,-1):
  right.insert(0,{r:n[i][r]+max(val+edges[i][r][t]for t,val in right[0].items())for r in ix[i+1]})
 assert max(right[0].values())==max(left[-1].values())<0
 totals=[]
 for i in range(9):
  tests=0;permits=0;possible=False
  for l,r,t in itertools.product(*ix[i:i+3]):
   A=n[i][r]+(left[i-1][l]+edges[i-1][l][r]if i else 0)+(right[i+1][t]+edges[i][r][t]if i<8 else 0)
   assert A<0
   x,u,_=local(s,i,l,r,t);y,w,_=local(h,i,l,r,t)
   B=A*(x+y)+w*w-u*u
   C=A*x*y+w*w*x-u*u*y
   # Sign of A+Bp+Cp² for any p>=0 after clearing positive denominators.
   admits=C>0 or (B>0 and (C==0 or B*B>4*A*C))
   tests+=1;permits+=int(admits)
   if i==0:
    assert C>0
    def f(k):
     p=k/(M[i]**2*D)
     return A+p*(B+p*C)
    assert f(Klo)<0
    possible=possible or f(Khi)>0
   else:
    assert not admits
    # Rule out a tangent equality and the infinite limit as well.
    assert C<0 and (B<=0 or B*B<4*A*C)
  if i==0:assert possible
  totals.append(dict(gap=i+1,triples=tests,crossing=permits))
 return F(max(right[0].values()),D),totals
def certificate(n,m,lo,hi,slo,shi):
 z=prepare(n,m)
 M,D,s,h,ix=z
 base,counts=only_one(z,F(slo),F(shi))
 upper,w=bound(z,F(lo))
 assert upper<0
 actual,a,b=witness(z,F(hi),w)
 assert actual>0
 return dict(level=n,grid=m,layouts=m**8,denominator=D,lower_pivot=min(s[2],h[2]),free_max_delta=str(base),one_gap=counts,single_bracket=[slo,shi],safe_through=lo,reversal_at=hi,upper_delta_safe=str(upper),witness_delta=str(actual),upper_delta_J=float(upper),witness_delta_J=float(actual),short_J=float(a),tall_J=float(b),witness_choices=w,witness_springs=[hi]+['0']*7+[hi])
def run(out=DEST):
 args=[(1,17,'18984.6804','18984.6805','19007.8625','19007.8626'),(1,33,'18587.1299','18587.1300','18608.7178','18608.7179')]
 z=[certificate(*p)for p in args]
 out.mkdir(parents=True,exist_ok=True)
 (out/'certificate.json').write_text(json.dumps(z,indent=2),encoding='utf8')
 for a in z:print(a['grid'],a['safe_through'],a['upper_delta_J'],a['reversal_at'],a['witness_delta_J'],a['witness_choices'])
 return z
if __name__=='__main__':run()


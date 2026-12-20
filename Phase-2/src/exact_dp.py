"""Integer check on exported floating work coefficients. No FE code or SciPy.
All discrete selections use one attachment per gap. There is no interval claim about geometry.
"""
import os,numpy as np,json,sys,csv
from pathlib import Path
from fractions import Fraction
R=Path(__file__).resolve().parents[1]
E=Path(os.environ.get('TITAN_OUT',str(R)))/'extension'
def integer_graph(a,b,m):
 # Convert the actual binary64 numbers exactly. The power of 2 is common to both graphs.
 n=9*m
 rows=[]
 for h in (a,b):
  assert h.shape==(n,n) and np.isfinite(h).all()
  edge=np.abs(np.arange(n)[:,None]//m-np.arange(n)[None,:]//m)>1
  assert not h[edge].any()
  rows.extend([float(x).as_integer_ratio()for x in h.flat])
 u=max(y for x,y in rows)
 def cost(x):
  p,q=float(x).as_integer_ratio()
  return p*(u//q)
 def graph(h):
  # Ordered Q may be asymmetric at the level of roundoff. Include both entries.
  return ([[cost(h[i*m+j,i*m+j])for j in range(m)]for i in range(9)],
   [[[cost(h[(i-1)*m+j,i*m+k])+cost(h[i*m+k,(i-1)*m+j])for k in range(m)]for j in range(m)]for i in range(1,9)])
 return u,graph(a),graph(b)
def solve(G,H,m,first=None,restriction=None,upper=True):
 # Work backwards from gap 9. Each state stores both works separately and a witness.
 # At ratio p/q the largest q*Wa - p*Wb is zero precisely at the global maximum.
 # A secondary exact dynamic program checks that every denominator is strictly positive.
 nodes,edges=G;nv,ev=H
 def choices(i):
  if restriction is not None and not ((restriction>>i)&1):return [m-1]
  if i==0 and first is not None:return [first]
  return range(m)
 def optimize(p,q,mode=1):
  def score(z):return mode*(z[0]*q-z[1]*p)
  step={i:(nodes[8][i],nv[8][i],(i,))for i in choices(8)}
  for j in range(7,-1,-1):
   step={i:max(((x+nodes[j][i]+edges[j][i][k],y+nv[j][i]+ev[j][i][k],(i,)+l)for k,(x,y,l)in step.items()),key=score)for i in choices(j)}
  return max(step.values(),key=score)
 assert optimize(1,0)[1]>0
 p,q=1,1
 for i in range(64):
  a,b,route=optimize(p,q,1 if upper else -1)
  if a*q-b*p==0:
   return Fraction(a,b),route,i+1
  p,q=a,b
 raise ValueError('ratio not resolved')
def minimize_work(G,restriction,m):
 # Independent suffix minimization for the different-layout comparison.
 nodes,edges=G
 tail=nodes[-1][:]
 for i in reversed(range(8)):
  ids=range(m) if restriction&(2<<(i))else [m-1]
  tail=[base+min(tail[j]+edges[i][k][j]for j in ids)for k,base in enumerate(nodes[i])]
 return min(tail)if restriction&1 else tail[-1]
def check(e):
 with np.load(e/'layout_costs.npz')as z:
  data={k:z[k]for k in z.files}
 with open(e/'paired_extremes.csv',newline='')as f:allrows=list(csv.DictReader(f))
 out=[];main={};focus=[]
 for name in data:
  if not name.endswith('short'):continue
  j,n,m=(int(s[1:])for s in name.split('_')[:3])
  u,x,y=integer_graph(data[name],data[name[:-5]+'high'],m)
  assert minimize_work(x,511,m)>0 and minimize_work(y,511,m)>0
  for k in ('except','full'):
   value,path,it=solve(x,y,m,m-1 if k=='except'else None)
   row=next(r for r in allrows if int(r['frame'])==j and int(r['level'])==n and int(r['grid'])==m and int(r['options'])==m and
     r['method']=='reference' and float(r['change'])==1 and r['scope']==k)
   assert abs(float(row['max'])-float(value))<1.e-9
   out.append(dict(frame=j,level=n,m=m,scope=k,paths=m**(8 if k=='except'else 9),fn=value.numerator,fd=value.denominator,
    G=float(value),witness=list(path),iterations=it,residual=0))
  if (j,n,m)==(0,1,17):
   for i in range(17):
    a,lo,_=solve(x,y,m,i,upper=False)
    b,hi,_=solve(x,y,m,i)
    focus.append(dict(center=round(.10+.05*i,3),lo=float(a),hi=float(b),max_below=bool(b<1),min_above=bool(a>1)))
   gains=[Fraction(minimize_work(x,k,m),minimize_work(y,k,m))for k in range(512)]
   with open(e/'gap_subsets.csv',newline='')as z:
    for r in csv.DictReader(z):
     if r['kind']=='one'and r['design']=='reference':
      assert abs(float(r['G'])-float(gains[int(r['subset'])]))<1.e-9
   main=dict(min_with=float(min(gains[1::2])),max_without=float(max(gains[::2])),cases=len(gains))
   assert min(gains[1::2])>1 and max(gains[::2])<1
 print('Certified 512 masks and',len(out),'rational extrema',main)
 return dict(extremes=out,conditional=focus,subsets=main)
if __name__=='__main__':
 if len(sys.argv)>1:
  k=check(Path(sys.argv[1]))
  assert k==json.loads((Path(sys.argv[1])/'layout_proof.json').read_bytes())
 else:(E/'layout_proof.json').write_text(json.dumps(check(E),indent=2))


"""Certified rectangular sensitivity points for simultaneous entry and dorsal restraint."""
from passive_certificate import prepare,F,ceil,bound,witness,DEST,O
import math,json,csv
from pathlib import Path
def entryparam():
 with open(O/'extension/entry_envelope.csv',encoding='utf-8')as f:
  a=sorted([r for r in csv.DictReader(f)if r['case']=='0' and r['frame']=='0' and r['drive']=='0'],key=lambda d:float(d['scale']))
 assert len(a)==2 and all(r['lo']=='0' and r['hi']=='inf' for r in a)
 return [(F(r['B']),F(r['D']))for r in a]
def change(z,k):
 # All integers below are multiplied by the SAME new denominator.
 M,D,s,h,ix=z
 shift=[B*k/(d*(d+k))for B,d in entryparam()]
 T=math.lcm(D,*[c.denominator for c in shift])
 def adjust(g,q):
  n=[[(T//D)*x for x in row]for row in g[0]]
  n[0][-1]-=int(T*q)
  e=[[[(T//D)*x for x in row]for row in a] for a in g[1]]
  p=[n[0][-1]];low=min(p)
  for i,a in enumerate(e):
   edge=a if i else a[-1:]
   p=[n[i+1][y]-max(ceil(row[y]**2,val)for val,row in zip(p,edge))for y in range(len(n[i+1]))]
   low=min(low,min(p))
  assert low>0
  return n,e,low
 return M,T,adjust(s,shift[0]),adjust(h,shift[1]),ix
def monotone(z,kmax=28000,U=20000):
 # x=1-PQx in fractional moments. Bound the short infinity norm by the
 # Neumann majorant, and the first tall component by its diagonal alone.
 M,D,s,h,ix=z
 R=[]
 for j,N in enumerate(ix[1:-1]):
  vals=[]
  for r in N:
   w=s[0][j][r]
   if j:w-=min(s[1][j-1][l][r]for l in ix[j])
   if j<8:w-=min(s[1][j][r][t]for t in ix[j+2])
   vals.append(U*w/(D*M[j]**2))
  R.append(max(vals))
 c=max(R);assert c<1
 lower=1/(1+U*h[0][0][-1]/(D*M[0]**2))
 upper=1/(1-c)
 (u,p),(v,q)=entryparam()
 lo=lower**2*v/(kmax+q)**2
 hi=upper**2*u/p**2
 assert lo>hi
 change(z,kmax)
 return dict(U=U,kmax=kmax,short_infinity_upper=float(upper),tall_first_lower=float(lower),derivative_lower=float(lo-hi),exact_guaranteed=bool(lo>hi))
def run(out=DEST):
 # Coordinates chosen after floating-point reconnaissance. The calculations
 # either prove both strict inequalities or stop. No statistical significance.
 z=prepare(1,17);b=monotone(z);print('Monotonicity',b)
 rows=[]
 for k,aa in [(0,'18984.68'),(5000,'15570.70'),(10000,'12263.83'),(15000,'8729.48'),(20000,'5218.77'),(25000,'1820.33')]:
  y=change(z,k);u=F(aa);v=u+F(1,100)
  f,w=bound(y,u)
  d,a,g=witness(y,v,w)
  assert f<0<d,(k,float(f),float(d))
  rows.append(dict(k=k,through=float(u),counter=float(v),upper_J=float(f),witness_J=float(d),choices=w))
 # Pure entry crossing, U=0. Monotonicity holds throughout the rectangle.
 t=F('27745.5942');l=t+F(1,10000)
 f,w=bound(change(z,t),F(0))
 d,_,_=witness(change(z,l),F(0),w)
 assert f<0<d
 raw=dict(entry_source='Case 0, frame 0, zero drive, upper position. Decimal B and D from entry_envelope.csv.',monotonicity=b,rectangles=rows,entry_only=dict(through=float(t),counter=float(l),upper_J=float(f),witness_J=float(d),choices=w))
 out.mkdir(parents=True,exist_ok=True)
 (out/'frontier_exact.json').write_text(json.dumps(raw,indent=2),encoding='utf-8')
 print('Verified',len(rows),'rectangles plus an entry-only bracket')
 return raw
if __name__=='__main__':run()


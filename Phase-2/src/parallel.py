"""Adversarial common layouts with parallel elastic joint moments. Units N m / rad.
All posterior tests act on exactly one of two mechanically different systems.
No specimen-specific background values are assigned.
"""
from pathlib import Path
from itertools import product
import os,sys,json,csv
import numpy as np
from scipy.optimize import brentq
R=Path(__file__).resolve().parents[1];O=Path(os.environ.get('TITAN_OUT',str(R)))
E=O/'extension';POST=O/'robust'
def save(name,rows):
 POST.mkdir(exist_ok=True)
 with open(POST/(name+'.csv'),'w',encoding='utf8',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),lineterminator='\n');w.writeheader()
  w.writerows(rows)
def moments():
 with open(O/'results/post_geometry.csv',encoding='utf8')as f:
  return np.array([float(x['moment_next_Nm'])*.02 for x in list(csv.DictReader(f))[1:-1]])
def qpair(n=1,m=17):
 with np.load(E/'layout_costs.npz')as z:
  return [z[f'f0_n{n}_m{m}_{a}']for a in ['short','high']]
def series(v):return '/'.join(format(x,'.10g')for x in v)
def frompath(ids,m):return np.arange(9)*m+np.array(ids,dtype=int)
def seq(ids,m):return series(.1+.8*np.array(ids)/(m-1))
def decompose(q,ns):
 # For an allowed layout of moment shares x, W_spring-free = x^T Q x
 # Store each row's signed and absolute sums as functions of three choices.
 m=q.shape[0]//9
 q=.5*(q+q.T)
 ix=np.arange(m*9)//m
 assert not q[np.abs(ix[:,None]-ix)>1].any()
 node=[m*i+v for i,v in enumerate(ns)]
 out=[];p=None;low=np.inf
 for i,a in enumerate(node):
  d=q.diagonal()[a]
  l=q[np.ix_(node[i-1],a)]if i else np.zeros((1,len(a)))
  h=q[np.ix_(a,node[i+1])]if i<8 else np.zeros((len(a),1))
  assert np.max(l)<=0 and np.max(h)<=0
  # Lower bound on every pivot over every allowed prefix. This is the sharp
  # bound by terminal choice, since the incoming dimension is scalar.
  p=d if not i else d-np.max(l**2/p[:,None],axis=0)
  low=min(low,np.min(p))
  u=d[None,:,None]
  w=l[:,:,None]+h[None,:,:]
  out.append(dict(diag=u,u=u+w,d=u-w,off=w))
 assert low>0
 return out,float(low)
def maximize(vals):
 # Index convention for each tensor is left, current, right, with sentinel ends.
 k=np.zeros(vals[0].shape[:2]);paths=[]
 for f in vals:
  y=f+k[:,:,None]
  paths.append(y.argmax(0));k=y.max(0)
 score=k.max()
 ij=[int(k.argmax()),0]
 for v in paths[:0:-1]:ij.insert(0,int(v[ij[0],ij[1]]))
 return float(score),ij[:-1]
def marginals(vals):
 past=[];a=np.zeros(vals[0].shape[:2])
 for f in vals:
  past.append(a[:,:,None]);a=(a[:,:,None]+f).max(0)
 future=[];b=np.zeros(vals[-1].shape[1:])
 for f in vals[::-1]:
  future.insert(0,b[None,:,:]);b=(b[None,:,:]+f).max(2)
 return [u+v+w for u,v,w in zip(past,vals,future)]
def system(n=1,m=17,sub=None):
 q=qpair(n,m);M=moments()
 if sub is None:sub=np.arange(m)
 ns=[np.array([m-1])]+[np.asarray(sub)]*8
 (s,p),(h,r)=[decompose(z,ns)for z in q]
 v=[a['u']-b['u']for a,b in zip(s,h)]
 base,path=maximize(v)
 assert base<0
 f=marginals(v)
 assert max(abs(x.max()-base)for x in f)<1.e-12
 def expand(choices):return [ns[i][k]for i,k in enumerate(choices)]
 def exact(choices,k,full=False):
  j=frompath(expand(choices),m)
  out=[]
  for mat in q:
   C=mat[np.ix_(j,j)];C=(C+C.T)*.5
   # Primal angular compliance and independent minimization in fractional moments.
   H=C/np.outer(M,M);ks=np.asarray(k)
   theta=np.linalg.solve(np.linalg.inv(H)+np.diag(ks),M)
   moment=M-ks*theta
   force_share=np.linalg.solve(np.eye(9)+np.diag(ks/M**2)@C,np.ones(9))
   assert min(force_share)>0
   W=M@theta
   W2=force_share@C@force_share+np.dot(ks,theta**2)
   assert np.max(abs(moment/M-force_share))<5.e-9 and abs(W-W2)<1.e-9
   out.append((W,theta,np.linalg.inv(np.linalg.inv(H)+np.diag(ks)),min(force_share)))
  if full:return out
  return out[0][0]-out[1][0]
 def safe(U):
  z=[]
  for a,b,d,g in zip(s,h,v,np.broadcast_to(U,9)/M**2):
   # For arbitrary 0 <= k_i <= U the short work reduction is bounded below
   # by replacing Q_short with diag(absolute row sums). The tall reduction
   # is bounded above by replacing Q_high with 0. The difference of the two
   # bounds is convex in each k_i and takes its maximum at one of its ends.
   term=g*(b['u']**2-a['u']**2/(1.+g*a['d']))
   z.append(d+np.maximum(0,term))
  return maximize(z)
 def locus(i,k):
  g=k/(M[i]**2)
  z=list(v);a,b=s[i],h[i]
  z[i]=z[i]+g*(b['u']**2/(1+g*b['diag'])-a['u']**2/(1+g*a['diag']))
  return maximize(z)
 return dict(q=q,M=M,m=m,n=n,ns=ns,s=s,h=h,v=v,base=base,path=path,f=f,expand=expand,exact=exact,safe=safe,locus=locus,pivot=min(p,r))
def thresholds(z):
 out=[]
 for i,(a,b,t)in enumerate(zip(z['s'],z['h'],z['f'])):
  x,y=a['diag'],b['diag']
  l=t*(x+y)+b['u']**2-a['u']**2
  q=t*x*y+b['u']**2*x-a['u']**2*y
  D=l*l-4*t*q
  have=(D>0)&((q>0)|(l>0))
  # Strict inequality is needed, a double root alone would not qualify.
  with np.errstate(all='ignore'):
   r=np.sqrt(D)
   first=np.where(have,np.where(l>=0,-2*t/(l+r),(-l+r)/(2*q)),np.inf)
   back=np.where(have&(q<0),(-l-r)/(2*q),np.inf)
  k=float(first.min()*z['M'][i]**2)
  record=dict(level=z['n'],grid=z['m'],gap=i+1,triples=t.size,admit=int(have.sum()),returns=int(np.isfinite(back).sum()),K=k,free_max=z['base'],limit_max=float(np.max(q/(x*y))),layout='',residual=None,over_ratio=None,W_short=None,W_high=None)
  if np.isfinite(k):
   v,u=z['locus'](i,k)
   ks=np.zeros(9);ks[i]=k
   r=z['exact'](u,ks)
   ab=z['exact'](u,ks*1.01,True)
   assert abs(r)<2.e-10 and abs(v)<1.e-10 and z['locus'](i,k*.9999)[0]<0
   record.update(layout=seq(z['expand'](u),z['m']),residual=r,over_ratio=ab[0][0]/ab[1][0],W_short=ab[0][0],W_high=ab[1][0])
  out.append(record)
 return out
def ceiling(z):
 f=z['safe']
 k=brentq(lambda x:f(x)[0],0,1.e7)
 return k,f(k)[1]
def entry(z):
 assert (z['n'],z['m'])==(1,17)
 # With first attachment fixed, the extra work is independent of the eight choices.
 with open(E/'entry_envelope.csv',encoding='utf8')as f:
  rows=[d for d in csv.DictReader(f) if float(d['frame'])==0 and float(d['drive'])==0 and int(d['case'])==0]
 assert len(rows)==2
 def extra(k):
  return sum((1 if float(d['scale'])<1 else -1)*(-float(d['B'])/float(d['D']))*k/(k+float(d['D']))for d in rows)
 y=[extra(k)for k in np.geomspace(.01,1.e10,100)]
 assert np.min(np.diff(y))>0
 lo= -maximize([-v for v in z['v']])[0]
 hi=z['base']
 q=[]
 for k in [0.,brentq(lambda k:hi+extra(k),0.,1.e7),89255.2367,101613.246,200000.,1200000.,1.e20]:
  q.append(dict(k=k,correction=extra(k),min_delta=lo+extra(k),max_delta=hi+extra(k),witness_hi=seq(z['expand'](z['path']),17)))
 return q
def reduced(z,lower,upper,budget):
 # Eliminate the first angular spring exactly, enclose its influence on the
 # next gradient over [lower,upper] and bound the eight remaining reductions.
 # A downward diagonal update of the first surviving row can only reduce
 # its absolute row sum, since the new diagonal stays positive.
 s,h=z['s'],z['h']
 P=np.broadcast_to(budget,9)/z['M']**2
 a=lower/z['M'][0]**2;b=upper/z['M'][0]**2
 def delta(p):
  return p*(h[0]['u']**2/(1+p*h[0]['diag'])-s[0]['u']**2/(1+p*s[0]['diag']))
 vs,vh=[abs(u[0]['u'])for u in (s,h)]
 denom=vs*h[0]['diag']-vh*s[0]['diag']
 with np.errstate(all='ignore'):
  critical=np.clip(np.divide(vh-vs,denom,out=np.zeros_like(vh),where=denom!=0.),a,b)
 bound=np.maximum.reduce([delta(a),delta(b),delta(critical)])
 u=[]
 for j,v in enumerate(z['v']):
  if not j:
   u.append(v+bound);continue
  if j==1:
   def update(q,p):
    t=q[0]
    return q[1]['u']-(p*t['u']*t['off']/(1+p*t['diag'])).reshape(1,-1,1)
   xl,xh=update(s,a),update(s,b)
   short=np.where(xl*xh<=0.,0.,np.minimum(xl**2,xh**2))
   high=np.maximum(update(h,a)**2,update(h,b)**2)
  else:short=s[j]['u']**2;high=h[j]['u']**2
  u.append(v+np.maximum(0.,P[j]*(high-short/(1.+P[j]*s[j]['d']))))
 return maximize(u)
def tighter(z,lim,parts=1):
 pts=np.linspace(0,lim,parts+1)
 return max(reduced(z,x,y,lim)for x,y in zip(pts,pts[1:]))
def endpoints(z,U,first=True,last=True):
 # End updates are independent because gap 1 is not adjacent to gap 9.
 # row sum and off-diagonal data at the end have the required transpose
 # by a reshape, including degenerate grids.
 s,h=z['s'],z['h']
 K=np.broadcast_to(U,9)/z['M']**2
 active=[i for i,b in [(0,first),(8,last)]if b]
 v=list(z['v'])
 for j in range(9):
  if j in active:
   a,b=s[j],h[j];x,y=a['diag'],b['diag'];u,g=abs(a['u']),abs(b['u'])
   d=u*y-g*x
   k=np.clip(np.divide(g-u,d,out=np.zeros_like(g),where=(d!=0.)),0.,K[j])
   def f(p):return p*(g*g/(1+p*y)-u*u/(1+p*x))
   v[j]=v[j]+np.maximum(0.,np.maximum(f(K[j]),f(k)))
   continue
  if j-1 in active or j+1 in active:
   i=0 if j==1 else 8
   def limits(q):
    a=q[i]
    term=K[i]*a['off']*a['u']/(1.+K[i]*a['diag'])
    correction=term.transpose(1,2,0)if i==0 else term.transpose(2,0,1)
    return q[j]['u'],q[j]['u']-correction
   l,r=limits(s)
   short=np.where(l*r<=0.,0.,np.minimum(l*l,r*r))
   l,r=limits(h)
   high=np.maximum(l*l,r*r)
  else:short=s[j]['u']**2;high=h[j]['u']**2
  v[j]=v[j]+np.maximum(0.,K[j]*(high-short/(1.+K[j]*s[j]['d'])))
 return maximize(v)

def add_entry(k,level=1,m=17,data=None):
 # The primary grid furnished the entry coefficients at its .90 center.
 # That local patch and mesh level are identical on the 33-position grid.
 assert level==1
 if data is None:
  from frontier import entryparam
  data=np.array(entryparam(),float)
 z=system(level,m);q=z['q']
 for i,name in enumerate(['s','h']):
  B,D=data[i];shift=B/D*(k/(D+k))
  q[i][m-1,m-1]-=shift
  d,low=decompose(q[i],z['ns']);z[name][:]=d
  assert low>0
 z['v'][0]=z['s'][0]['u']-z['h'][0]['u']
 z['base'],z['path']=maximize(z['v'])
 return z
def frontier(m):
 cap=brentq(lambda k:add_entry(k,1,m)['base'],0.,30000.)
 rows=[]
 for k in list(range(0,int(cap),500))+[cap]:
  z=add_entry(k,1,m)
  u=brentq(lambda x:endpoints(z,x)[0],0.,25000.) if k!=cap else 0.
  v,ix=endpoints(z,u)
  a,b=z['exact'](ix,np.r_[u,np.zeros(7),u],True)
  assert abs(a[0]-b[0])<1.e-9
  rows.append(dict(grid=m,k=k,ceiling=u,short=a[0],high=b[0],resid=abs(a[0]-b[0]),layout=seq(z['expand'](ix),m)))
 return rows
def lower_grid():
 # Exhaust the reduced three-center family at selected scalar levels. Direct
 # solve in angles, no envelope reduction. Additional support-box corners
 # checked in the exhaustive binary family.
 rows=[]
 for choices in [[0,8,16],[0,16]]:
  z=system(sub=choices)
  M=z['M']
  p=np.array([[16]+list(t)for t in product(choices,repeat=8)])
  indices=p+np.arange(9)*17
  C=[.5*(q+q.T)[indices[:,:,None],indices[:,None,:]]/np.outer(M,M)for q in z['q']]
  K=[np.linalg.inv(q)for q in C]
  def diff(mask):
   return np.diff(np.array([M@np.linalg.solve(A+np.diag(mask),np.tile(M,(len(p),1))[...,None]) for A in K])[::-1],axis=0).ravel()
  vals=diff(np.zeros(9))
  assert abs(vals.max()-z['base'])<1.e-10
  for j in range(9):
   for c in [19000.,36000.,1.e6]:
    h=np.eye(9)[j]*c
    d=diff(h)
    t=z['locus'](j,c)[0]
    rows.append(dict(grid=len(choices),models=len(p),kind='single',gap=j+1,limit=c,actual=d.max(),bound=t,err=t-d.max()))
    assert abs(t-d.max())<1.e-10
  if len(choices)==2:
   u=brentq(lambda x:endpoints(z,x)[0],0.,1.e6)
   for k in [18984.,u]:
    v=max(diff(k*np.array(h)).max()for h in product([0,1],repeat=9))
    t=endpoints(z,k)[0]
    rows.append(dict(grid=2,models=len(p)*512,kind='box vertices',gap=0,limit=k,actual=v,bound=t,err=t-v))
    assert t-v>-1.e-10
 return rows
def anchor(z,k):
 level=z['n'];m=z['m']
 a=z['safe'](k)[0];b=tighter(z,k)[0];t,ix=endpoints(z,k)
 K=np.r_[k,np.zeros(7),k]
 s,h=z['exact'](ix,K,True)
 return dict(level=level,grid=m,k=k,base_safe=a,first_eliminated=b,ends_eliminated=t,witness=s[0]-h[0],gap=t-s[0]+h[0],work_short=s[0],work_high=h[0],uniform_same=z['exact'](ix,np.full(9,k)),layout=seq(z['expand'](ix),m))
def run():
 single=[];summary=[];controls=[];dem=[]
 for n,m in [(1,17),(1,33),(0,17),(2,17)]:
  z=system(n,m)
  results=thresholds(z);single.extend(results)
  w=ceiling(z)[0]
  v=brentq(lambda x:tighter(z,x)[0],0.,22000.)
  u=brentq(lambda x:endpoints(z,x)[0],0.,22000.)
  t,ix=endpoints(z,u)
  assert abs(z['exact'](ix,np.r_[u,np.zeros(7),u]))<1.e-10
  ir=results[0]['K']
  summary.append(dict(level=n,grid=m,base=z['base'],pivot=z['pivot'],simple=w,first=v,sharp=u,limit_one=ir,witness=seq(z['expand'](ix),m),crossed=sum(np.isfinite(a['K'])for a in results)))
  for k in [0.,10000.,18000.,u,20000.,25000.,30000.,60000.]:
   controls.append(anchor(z,k))
  if n==1 and m==17:
   save('entry_only',entry(z))
   for i in range(9):
    for k in [0.,1000.,10000.,19000.,20000.,25000.,50000.,100000.,1.e6,1.e7]:
     val,u0=z['locus'](i,k)
     a,b=z['exact'](u0,np.eye(9)[i]*k,True);assert abs(a[0]-b[0]-val)<1.e-9
     dem.append(dict(gap=i+1,k=k,max_delta=val,witness_G=a[0]/b[0],layout=seq(z['expand'](u0),17)))
 save('single',single);save('ceiling',summary);save('compare',controls);save('profiles',dem)
 save('frontier',frontier(17)+frontier(33));save('exhaustive',lower_grid())
 print('Tested',len(single),'spring locations and grids')
if __name__=='__main__':run()


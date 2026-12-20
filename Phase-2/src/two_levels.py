"""Separate interspinous levels. Dual convex reduction and interval certificate.
All joints are force controlled except the unforced entry spring and fixed posterior roots.
Units N, m, rad. Every gap sees integrated loads on the same compliant posts.
"""
from prism import Bar,mounting,evaluate_bar,replace,block_diag
from transfer import EA,PITCH
from tilt import fitted,task
from iso3 import batch
from sections import R,O,OUT
from itertools import product
from scipy.optimize import lsq_linear
from functools import lru_cache
import pandas as pd,numpy as np,json,sys,os
from pathlib import Path
bands=[(.8,1.),(.15,.35),(.40,.60),(.60,.80)]
levels=np.array([.9,.25,.5,.7])
frames=[0,22,36,30]
inf=float('inf')
PROD=OUT/'extension'
def save(a,s):
 PROD.mkdir(parents=True,exist_ok=True)
 a.to_csv(PROD/(s+'.csv'),float_format='%.12g',index=False,lineterminator='\n')
@lru_cache(None)
def structure():
 bars={d['id']:b for d,b in fitted()if d['id']in frames}
 _,v,m=mounting()
 axes=np.vstack([v[0]-[2*PITCH,0.],v[0]-[PITCH,0.],v])
 for j,q in bars.items():bars[j]=[replace(q[0],x=q[0].x-i*PITCH)for i in [2,1]]+q
 return bars,(axes[1:]+axes[:-1])/2,m[1:]*.02
def surface(c):
 h,a,w,s,l=c
 C,z=evaluate_bar(Bar(0.,0.,h,a,w,s),l,len(bands),bands)
 return dict(C=C.tolist(),**z)
def material(schedule):
 todo=sorted(set(task(t.short(f),n)for j,n in schedule for t in structure()[0][j]for f in (.4,1.)))
 rows=batch(surface,todo,'twolevel',4)
 return {q:np.asarray(b['C'])for q,b in zip(todo,rows)},pd.DataFrame([{k:v for k,v in b.items()if k!='C'}for b in rows])
def lay(j,f):
 a,v,m=structure();a=[t.short(f)for t in a[j]]
 r=[];e=[];ports=[];ll=[]
 for h,p in enumerate(levels):
  A=np.zeros((12,13*16))
  for k,(u,t,w)in enumerate(zip(a[:-1],a[1:],v)):
   x=u.at(p,1);y=t.at(p,-1);L=np.linalg.norm(y-x);g=(y-x)/L
   # Positive stretch along a straight, initially unstrained link.
   leverage=(x[1]-w[1])*g[0]-(x[0]-w[0])*g[1]
   ex=min(g[0]-g[1]*u.slope,g[0]-g[1]*t.slope)
   i=k*16+h*4
   A[k,i+2:i+4]=-g
   A[k,i+16:i+18]=g
   r.append(leverage);ll.append(L)
   e.append(dict(frame=j,scale=f,band=p,gap=k,span=L,arm=leverage,exit=ex,valid=bool(ex>0 and leverage>0),angle_deg=np.degrees(np.arctan2(g[1],g[0]))))
  ports.append(A)
 return dict(r=np.array(r),L=np.array(ll),A=np.vstack(ports),g=pd.DataFrame(e),bars=a)
def schedule():return [(j,1)for j in frames]+[(0,0),(0,2)]
def prepare(only=False):
 out={};entries=[];cases=schedule()
 if not only:
  c,mesh=material(cases);save(mesh,'strip_solves')
 maxerr=0.
 for j,n in cases:
  for f in (.4,1.):
   d=lay(j,f)
   if n==1:entries.append(d['g'])
   if only:continue
   h=[c[task(t,n)]for t in d['bars']]
   A=d['A']
   d['B']=A@block_diag(*h)@A.T
   if n==1:
    from sweep import raw
    q,m,_=raw(j)[int(f==1.)]
    S=q['A']@block_diag(*m)@q['A'].T
    assert np.allclose(q['r'],d['r'][:12],atol=1.e-8,rtol=1.e-9)
    maxerr=max(maxerr,abs(S-d['B'][:12,:12]).max()/abs(S).max())
   out[(j,n,f)]=d
 assert maxerr<1.e-7
 geom=pd.concat(entries)
 save(geom,'strip_geometry')
 print('upper comparison',maxerr,'failures',len(geom[~geom.valid]))
 print(geom[~geom.valid][['frame','scale','band','gap','arm','exit']].head(15))
 return out,maxerr
if __name__=='__main__'and ('--plan'in sys.argv or '--strip'in sys.argv):
 prepare('--plan'in sys.argv)
 sys.exit(0)

K0=200000.
def make(pre,j,n,f,low=2,p=.5,budget='matched',end='tie'):
 d=pre[j,n,f]
 g=np.tile(np.arange(12),4)
 z=np.repeat(np.arange(4),12)
 idx=np.where(((z==0)&((g==0)|(p<1)))|((z==low)&(g>0)&(p>0)))[0]
 assert d['g'].iloc[idx].valid.all()
 r=d['r'][idx];L=d['L'][idx]
 main=z[idx]==0
 g=g[idx]
 ea=EA*np.where(main,1.-p,p)
 if budget=='matched':
  ea*=pre[j,n,1.]['L'][g]/L
 elif budget=='within':
  ea*=d['L'][g]/L
 else:assert budget=='area'
 ea[0]=np.inf if end=='tie'else EA
 S=d['B'][np.ix_(idx,idx)]+np.diag(L/ea)
 # Nine prescribed moments eliminate one force each. y contains either a free terminal
 # tension or the tensile force on the lower route in a doubly actuated trunk gap.
 m=structure()[2]
 b=np.zeros(len(g));v=[];l=[];u=[]
 for i in range(12):
  ids=np.where(g==i)[0]
  if i<3:
   for q in ids:
    a=np.zeros_like(b);a[q]=1.;v.append(a)
    l.append(-inf if i==0 and end=='tie'else 0.);u.append(inf)
  else:
   q=ids[0]
   b[q]=m[i-3]/r[q]
   if len(ids)>1:
    w=ids[1];a=np.zeros_like(b)
    a[q]=-r[w]/r[q];a[w]=1.
    v.append(a);l.append(0.);u.append(m[i-3]/r[w])
 T=np.stack(v,axis=1);r2=r*(g==2)
 assert b@r2==0 and np.linalg.eigvalsh(S).min()>0.
 return dict(S=S,g=g,r=r,m=m,ea=ea,main=main,b=b,T=T,l=np.array(l),u=np.array(u),
  H=T.T@S@T,c=T.T@S@b,a=T.T@r2,material=(ea[1:]*L[1:]).sum(),tie=end=='tie')
def bvls(d,k):
 assert k>0
 H=d['H']+np.outer(d['a'],d['a'])/k
 fac=np.linalg.cholesky(H)
 y=lsq_linear(fac.T,-np.linalg.solve(fac,d['c']),bounds=(d['l'],d['u']),method='bvls',tol=1.e-13)
 assert y.success
 return y.active_mask.astype(int),y.x
def branch(d,mask):
 # Fixed set of active bounds. The restraint is a rank-one update, so each feasibility
 # inequality is affine after multiplication by k+D. Returns an interval on k >= 0.
 H,c,g=d['H'],d['c'],d['a']
 f=(mask==0)
 a0=np.zeros(len(c))
 a0[mask<0]=d['l'][mask<0];a0[mask>0]=d['u'][mask>0]
 a1=np.zeros(len(c))
 M=H[np.ix_(f,f)]
 a0[f]=np.linalg.solve(M,-(H@a0+c)[f])
 a1[f]=-np.linalg.solve(M,g[f])
 D=-g@a1;b=g@a0;a1*=b
 assert D>=0
 grad0=H@a0+c
 grad1=H@a1+g*b
 assert max(abs(grad0[f]),default=0)<1.e-10
 bound=[]
 for i,op in enumerate(mask):
  if op==0:
   if np.isfinite(d['l'][i]):bound.append((a0[i]-d['l'][i],a1[i]))
   if np.isfinite(d['u'][i]):bound.append((d['u'][i]-a0[i],-a1[i]))
  else:
   bound.append((-op*grad0[i],-op*grad1[i]))
 lower=0.;upper=inf
 for p,q in bound:
  if p>0:lower=max(lower,-q/p-D)
  if p<0:upper=min(upper,-q/p-D)
  if p==0:assert q>=-1.e-10
 T=d['T']
 force=d['b']+T@a0
 return dict(lo=lower,hi=upper,D=D,B=b*b,U=force@d['S']@force,t0=force,t1=T@a1,mask=mask)
def sfrac(k):return k/(K0+k)if np.isfinite(k)else 1.
def kback(s):return s*K0/(1.-s)if s<1. else inf
def intervals(d):
 todo=[(0.,1.)];parts=[]
 while todo:
  l,u=todo.pop()
  if u-l<1.e-10:continue
  k=kback((l+u)/2)
  mask,x=bvls(d,k)
  h=branch(d,mask)
  a=sfrac(h['lo']);b=sfrac(h['hi'])
  assert a<=sfrac(k)+1.e-9 and b>=sfrac(k)-1.e-9,(a,b,sfrac(k))
  assert np.max(abs(h['t0']+h['t1']/(k+h['D'])-d['b']-d['T']@x))<1.e-4
  if a-l>1.e-10:todo.append((l,a))
  if u-b>1.e-10:todo.append((b,u))
  parts.append(h)
  if len(parts)>100:raise ValueError('partition divergent')
 parts.sort(key=lambda p:p['lo'])
 assert sfrac(parts[0]['lo'])<1.e-9 and sfrac(parts[-1]['hi'])>1.-1.e-9
 # At the origin all entry reactions vanish: positive arms, nonnegative tensions,
 # zero prescribed moment. The passive distal subproblem has no other load.
 # Check this limit independently before removing cancellation in -q/p - D.
 first=parts[0]
 assert first['lo'] <= 256*np.spacing(max(K0,first['D']))
 assert np.max(abs(force(first,0.)[d['g']<3]))<1.e-7
 direct(d,first,0.)
 first['lo']=0.
 for a,b in zip(parts,parts[1:]):
  assert abs(sfrac(a['hi'])-sfrac(b['lo']))<1.e-8
  k=b['lo']
  assert abs(work(a,k)-work(b,k))<1.e-7
 return parts
def select(B,k):
 for h in B:
  if sfrac(h['lo'])-1.e-9<=sfrac(k)<=sfrac(h['hi'])+1.e-9:return h
 raise ValueError(k)
def work(h,k):
 return h['U']+(h['B']/(h['D']+k)if h['B']else 0.)
def force(h,k):
 return h['t0']+(h['t1']/(k+h['D'])if h['D']else 0.)
def direct(d,h,k):
 # Recover active loads from the dual shape. Independently solve rotations and
 # all active link extensions without condensation, checking inactive inequalities.
 S,r,g,m=d['S'],d['r'],d['g'],d['m']
 p=force(h,k)
 positive=p>1.e-6
 if d['tie']:positive[0]=True
 move=np.arange(3,12)if k in (0,inf)else np.arange(2,12)
 J=(g[:,None]==move[None,:])*r[:,None]
 A=J[positive]
 H=S[np.ix_(positive,positive)]
 T=np.zeros((len(move),len(move)))
 if len(T)==10:T[0,0]=k
 X=np.block([[H,-A],[A.T,T]])
 F=np.r_[np.zeros(len(A)),np.zeros(len(move)-9),m]
 x=np.linalg.solve(X,F)
 t=np.zeros_like(p);t[positive]=x[:len(A)]
 theta=np.zeros(12)
 theta[move]=x[len(A):]
 if not k:
  i=(g==2);theta[2]=np.min((S[i]@t)/r[i])
 gap=S@t-r*theta[g]
 e=max(abs(gap[positive]).max(),-gap.min())
 err=abs(t-p).max()/max(1.,abs(p).max())
 w=m@theta[3:]
 ework=abs(w-work(h,k))/w
 assert err<1.e-7 and e<1.e-9 and ework<1.e-8 and min(t[1:])>=-1.e-7,(err,e,ework,k)
 active=[np.count_nonzero(positive&(~d['main'])&(g==j))for j in range(3,12)]
 mid=(~d['main'])&(g>=3)
 return dict(W=w,strain=(abs(t)/d['ea']).max(),peak=np.max(abs(np.degrees(theta[2:]))),entry=np.degrees(theta[2]),
  lower_moment=(t[mid]@r[mid])/m.sum(),lower_on=sum(active),upper_on=np.sum(positive&d['main']&(g>=3)),error_work=ework,
  error_force=err,error_gap=e,p1200=t[g==2].sum(),mat=d['material'])
def cross(B):
 # Exact real roots of the difference of two rational work curves on each
 # fixed-active-set interval. Solve in k/K0. Filter spurious poles at k=0.
 out=[]
 for s,h in product(*B):
  lo=max(s['lo'],h['lo']);hi=min(s['hi'],h['hi'])
  if lo>hi:continue
  u=s['U']-h['U'];a=s['D'];b=h['D'];v=s['B'];w=h['B']
  q=np.array([u*K0*K0,(u*(a+b)+v-w)*K0,u*a*b+v*b-w*a])
  for z in np.roots(q):
   y=z.real*K0
   if abs(z.imag)<1.e-8 and y>0 and sfrac(lo)-1.e-9<=sfrac(y)<=sfrac(hi)+1.e-9:
    assert abs(work(s,y)-work(h,y))<1.e-6
    if not any(abs(sfrac(y)-sfrac(i))<1.e-8 for i in out):out.append(y)
 return sorted(out)


def configs():
 for j,n in schedule():
  for budget in ['matched','within','area']:
   for low in [1,2,3]:
    for end in (['tie','soft']if n==1 else ['tie']):
     for p in (np.linspace(0,1,21)if n==1 else [0.,.5,1.]):yield j,n,budget,low,end,float(p)
def main():
 pre,e=prepare()
 segments=[];crossings=[];rows=[]
 for z,(j,n,budget,low,end,p) in enumerate(configs()):
  stamp=dict(frame=j,level=n,budget=budget,lower=levels[low],end=end,share=p)
  prob=[make(pre,j,n,f,low,p,budget,end)for f in (.4,1.)]
  pair=list(map(intervals,prob))
  if budget=='matched':assert abs(prob[0]['material']-prob[1]['material'])<1.e-7
  for h,B in zip(('short','high'),pair):
   for q in B:
    segments.append(dict(**stamp,height=h,**{k:q[k]for k in ('lo','hi','U','B','D')},active=','.join(map(str,q['mask'].tolist()))))
  roots=cross(pair)
  table=dict(**stamp,nroots=len(roots),first=roots[0]if roots else np.nan,second=roots[1]if len(roots)>1 else np.nan)
  for k in [0.,1.2e6,inf]:
   a,b=[direct(v,select(u,k),k)for v,u in zip(prob,pair)]
   gain=a['W']/b['W']
   rows.append(dict(**stamp,K=k,G=gain,**{'short_'+z:t for z,t in a.items()},**{'high_'+z:t for z,t in b.items()}))
   table[{0.:'open',1.2e6:'spring',inf:'locked'}[k]]=gain
  # Displacement solve at an interior point of every non-empty active set interval.
  for pr,parts in zip(prob,pair):
   for h in parts:direct(pr,h,kback(.5*(sfrac(h['lo'])+sfrac(h['hi']))))
  crossings.append(table)
 q=pd.DataFrame(crossings);t=pd.DataFrame(rows)
 q0=q.query("frame==0 and level==1 and end=='tie' and budget=='matched' and lower==.5").set_index('share')
 m=q0.loc[.5]
 test=q.query("level==1 and frame==0 and end=='tie' and budget=='within' and lower==.5 and share==0").iloc[0]
 assert abs(test.open-.8148560109367833)<1.e-9 and abs(test['first']-196859.399)<.01
 assert q.nroots.max()<=2
 score=dict(T1=bool(m.open<1.),T2=bool(m.spring>1.),T3=None,
  T4=bool(abs(m.open-q0.loc[0].open)>=.05),reference=m.open,restrained=m.spring,single=q0.loc[0].open,number=len(q),
  tests_scheduled=2*len(t)+len(segments),residual_sampled=t.filter(like='_error_').max().max(),upper_error=e,branches=len(segments))
 score['T3']=bool((int(m.nroots)>=1 and m['first']<1.2e6) and not (int(m.nroots)>1 and m.second<1.2e6))
 save(q,'route_roots');save(pd.DataFrame(segments),'route_intervals');save(t,'route_cases')
 print(score)
 print(q0.loc[[0,.1,.25,.5,.75,1]].round(6).to_string(index=False))
 print('roots',q.nroots.value_counts())
 (PROD/'route_score.json').write_text(json.dumps(score,indent=2,default=lambda x:x.item(),allow_nan=False))
if __name__=='__main__':main()

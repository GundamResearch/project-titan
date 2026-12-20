"""Analytic lower envelopes over the stiffness of a mobile entry.
Only the first loaded gap shares a linear post with the entry. The suffix is optimized
conditionally on its position, using the chain sparsity exactly.
"""
from allocation import *
from localize import free,bits,values
from two_levels import sfrac,kback
from sweep import raw
from pathways import M0
from numpy.polynomial import Polynomial
def suffix(Q):
 m=len(Q)//9
 d=Q.diagonal().reshape(9,m)
 z=np.broadcast_to(d[-1],(512,m)).copy()
 z[~free[:,8],:-1]=inf
 for j in range(7,-1,-1):
  E=2*Q[j*m:(j+1)*m,(j+1)*m:(j+2)*m]
  z=d[j]+np.min(z[:,None,:]+E[None,:,:],2)
  z[~free[:,j],:-1]=inf
 return z
def geometry(q,j,f,t,n,m,ref):
 # Assemble three upper terminal paths and the entire set of candidate trunk paths.
 bars,v,mom=structure()
 d=raw(j)[int(f==1)][0]
 b=[x.short(f)for x in bars[j]]
 cs=[q[task(y,n)+(m,)]for y in b[3:]]
 last=cs[0]
 # As in the chain geometry, the caudal three posts are identical.
 cap=evaluate_bar(b[0],n,1)[0]
 A=d['A'][:3,:16]
 S=A@block_diag(cap,cap,cap,last[-4:,-4:])@A.T
 S+=np.diag(np.r_[0.,d['L'][1:3]**2/(EA*ref[1:3])])
 sch=-np.linalg.solve(S[:2,:2],S[:2,2])
 assert sch[1]>=0
 a=S[2,2]+S[2,:2]@sch
 arm=d['r'][2]
 U=fixed(t,t['grid'],EA*ref[3:])
 w0=suffix(U['Q'])
 l=U['L'][0]
 c=[]
 for k,x in enumerate(t['grid']):
  u=b[3].at(x,1);z=b[4].at(x,-1)
  c.append(A[2,12:]@last[-4:,4*k+2:4*k+4]@((u-z)/l[k]))
 c=np.array(c)
 shift=c*U['solo'][0]
 # A positive cross-compliance can open a previously taut path.
 return dict(W=w0,a=a,r=arm,b=shift,S=S,D=arm*arm/a,vec=c,base=U,grid=t['grid'],scale=f)
def pair_settings(q,j=0,n=1,m=17):
 a,b=[system(j,n,f,m,q)for f in (.4,1.)]
 upper=raw(j)[1][0]['L']
 assert np.allclose(upper[3:],b['L'][:,-1])
 return [geometry(q,j,f,t,n,m,upper)for f,t in zip([.4,1.],[a,b])]
def values_at(p,k,m):
 a=p['a'];r=p['r'];b=p['b'];D=p['D']
 cost=-b*b/a+(m+b*r/a)**2/(k+D)
 if k>0:cost=np.where(b>m*r/k,m*m/k,cost)
 W=p['W']+cost
 return W.min(axis=1),W.argmin(axis=1)
def primal(p,ix,k,m,s):
 # Re-optimize one complete path using an independent forward DP with the
 # first placement fixed. Then solve all 12 tensions plus all mobile rotations.
 a=p['base'];mcount=len(p['grid'])
 Q=a['Q'].copy()
 H=Q.diagonal().copy()
 block=np.ones_like(H,dtype=bool).reshape(9,mcount)
 block[~free[s],:-1]=False
 block[0]=False;block[0,ix]=True
 H[~block.ravel()]+=1.e6
 np.fill_diagonal(Q,H)
 _,mask=dp(Q)
 idx=np.where(mask.ravel()>0)[0]
 assert idx[0]==ix and block.ravel()[idx].all()
 denom=a['solo'].ravel()[idx]
 S=block_diag(p['S'],a['Q'][np.ix_(idx,idx)]/np.outer(denom,denom))
 S[2,3]=S[3,2]=p['vec'][ix]
 r=np.r_[0.,0.,p['r'],a['r'].ravel()[idx]]
 g=np.arange(2 if k!=inf else 3,12)
 J=np.diag(r)[:,g]
 z=np.zeros((len(g),len(g)))
 if k!=inf:z[0,0]=k
 B=np.block([[S,-J],[J.T,z]])
 ext=np.r_[m,structure()[2]][g-2]
 u=np.linalg.solve(B,np.r_[np.zeros(12),ext])
 if u[2]<-1.e-8:
  assert k>0.
  keep=np.arange(len(u))!=2
  u[keep]=np.linalg.solve(B[np.ix_(keep,keep)],np.r_[np.zeros(12),ext][keep])
  u[2]=0.
  assert S[2]@u[:12]-J[2]@u[12:]>=-1.e-8 and max(abs(u[:2]))<1.e-6
 assert min(u[1:12])>=-1.e-6
 W=ext@u[12:]
 return W,min(u[1:12]),np.max(abs(u[12:]))
def envelope_standard(p,m,s):
 # Map k to x=D/(D+k) in [0,1]. Each candidate is affine in x.
 # An option is optimal on an interval or nowhere. Ties at boundaries are permitted.
 a,r,b=p['a'],p['r'],p['b']
 U=p['W'][s]-b*b/a
 B=(m+b*r/a)**2
 D=p['D'];h=B/D
 ids=np.where(np.isfinite(U))[0]
 def conv(x):return D*(1.-x)/x if x>0. else inf
 out=[]
 for i in ids:
  u,v=0.,1.;ok=True
  for j in ids:
   if i==j:continue
   y=h[i]-h[j]
   if y>0:v=min(v,(U[j]-U[i])/y)
   elif y<0:u=max(u,(U[j]-U[i])/y)
   elif U[i]>U[j]or (U[i]==U[j]and j<i):ok=False
  if v-u>1.e-12 and ok:
   out.append(dict(lo=conv(v),hi=conv(u),U=U[i],B=B[i],D=D,position=p['grid'][i],option=i))
 out.sort(key=lambda a:a['lo'])
 assert out[0]['lo']<1.e-7 and np.isinf(out[-1]['hi'])
 assert all(abs(y['lo']-x['hi'])<1.e-7 for x,y in zip(out,out[1:]))
 return out
def envelope(p,m,s):
 if p['b'].max()<=0:return envelope_standard(p,m,s)
 # In tilted geometries the entry can go slack for a low placement. Intersect
 # each candidate with its own release condition, then take the lower envelope.
 ids=np.flatnonzero(np.isfinite(p['W'][s]))
 a,r,b,D=p['a'],p['r'],p['b'],p['D']
 curves=[]
 for i in ids:
  t=p['W'][s,i]
  release=r*m/b[i]if b[i]>0 else inf
  if release>0:curves.append(dict(lo=0.,hi=release,U=t-b[i]**2/a,B=(m+b[i]*r/a)**2,D=D,position=p['grid'][i],option=i))
  if release<inf:curves.append(dict(lo=release,hi=inf,U=t,B=m*m,D=0. if m else D,position=p['grid'][i],option=i))
 cut=set([0.,inf]+[x['lo']for x in curves])
 for j,x in enumerate(curves):
  for y in curves[:j]:
   lo=max(x['lo'],y['lo']);hi=min(x['hi'],y['hi'])
   if lo>=hi:continue
   if x['D']==y['D']:
    if x['U']==y['U']:continue
    k=(y['B']-x['B'])/(x['U']-y['U'])-x['D']
    if lo<k<hi:cut.add(k)
   else:cut.update(knots([x],[y]))
 cut=sorted(q for q in cut if q>=0.)
 rows=[]
 for l,u in zip(cut[:-1],cut[1:]):
  if l==u:continue
  k=l*2+1. if np.isinf(u)else (l+u)/2.
  pick=min((z for z in curves if z['lo']<=k<=z['hi']),key=lambda z:z['U']+z['B']/(z['D']+k))
  if rows and all(rows[-1][f]==pick[f]for f in ['U','B','D','option']):rows[-1]['hi']=u
  else:rows.append({**pick,'lo':l,'hi':u})
 return rows
def knots(a,b):
 # Cross two continuous piecewise-rational work functions.
 points=[]
 for x,y in product(a,b):
  l=max(x['lo'],y['lo']);u=min(x['hi'],y['hi'])
  if l>u:continue
  v=x['U']-y['U'];p=x['D'];q=y['D']
  for z in np.roots([v,v*(p+q)+x['B']-y['B'],v*p*q+x['B']*q-y['B']*p]):
   if abs(z.imag)<1.e-7 and l-1.e-7<=z.real<=u+1.e-7 and z.real>0:
    if not any(abs(z.real-t)<1.e-6 for t in points):points.append(z.real)
 return sorted(points)
def run_cases():
 q=build(schedules())
 out=[];rows=[];assign=[];test=[];xover=[];summ=[]
 for j in frames:
  pair=pair_settings(q,j)
  for f in [0.,.25,.5,1.,1.5]:
   m=.02*M0()[2]*f
   for k in [0.,5.e4,1.2e5,2.e5,4.e5,1.2e6,inf]:
    (a,ia),(b,ib)=[values_at(p,k,m)for p in pair]
    g=a/b
    y=values(b)
    out.append(dict(frame=j,drive=f,k=k,upper=g[0],first=g[1],other=g[510],all_free=g[511],with1=int((g[free[:,0]]>1).sum()),
     without1=int((g[~free[:,0]]>1).sum()),min_with=g[free[:,0]].min(),max_without=g[~free[:,0]].max(),high_peak=y.argmax()+1,
     peak_share=y.max()/y.sum(),first_share=y[0]/y.sum(),short_first=pair[0]['grid'][ia[511]],high_first=pair[1]['grid'][ib[511]]))
    for case in [0,1,3,15,85,170,319,510,511]:
     for p,w,i in zip(pair,(a,b),(ia,ib)):
      z,minimum,peak=primal(p,i[case],k,m,case)
      test.append(dict(frame=j,drive=f,k=k,case=case,scale=p['scale'],W=w[case],minimum=minimum,peak=peak,error=abs(z-w[case])/w[case]))
   for s in range(512):
    tallies=dict(frame=j,drive=f,case=s)
    nets=[envelope(p,m,s)for p in pair]
    for p,ns in zip(pair,nets):
     if s in (0,1,3,510,511):
      for u in ns:
       v=(sfrac(u['lo'])+sfrac(u['hi']))*.5;k=kback(v)
       cost,idx=values_at(p,k,m)
       want=u['U']+u['B']/(k+u['D'])
       assert abs(want-cost[s])<1.e-8
       assign.append(dict(**tallies,scale=p['scale'],**u))
    choices=knots(*nets)
    for k in choices:
     w,z=[values_at(p,k,m)[0][s]for p in pair]
     assert abs(w/z-1)<1.e-8
    xover.append(dict(**tallies,branches_short=len(nets[0]),branches_high=len(nets[1]),roots=len(choices),
     first=choices[0]if choices else np.nan,last=choices[-1]if choices else np.nan))
 d,e,a,x=map(pd.DataFrame,[out,test,assign,xover])
 assert e.error.max()<1.e-8
 for t,l in zip([d,e,a,x],['response','check','envelope','crossings']):save(t,'entry_'+l)
 ref=d.query('frame==0')
 good=ref[(ref.min_with>1)&(ref.max_without<1)]
 record=dict(B4=bool(len(good)<len(ref)),ref_switch=len(good),ref_cases=len(ref),n_total=len(d),primary=d.iloc[0].all_free,
  checked=len(e),relative_error=e.error.max(),n_pairs=len(x),max_cross=int(x.roots.max()))
 print(record)
 print(ref.query('drive==0 or k==0')[['drive','k','upper','first','all_free','high_first','first_share','with1','without1']].round(5).to_string(index=False))
 (PROD/'entry_score.json').write_text(json.dumps(record,indent=2))
if __name__=='__main__':run_cases()

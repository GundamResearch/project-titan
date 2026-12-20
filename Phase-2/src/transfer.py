"""Terminal elastic support in series with intervening arcs.
Only the unilateral tensile shunts are active-set constrained. A bony link is bilateral.
No extra external moment, finite cord stiffness on trunk. Small displacement.
"""
from terminal import *
from itertools import product
from scipy.optimize import brentq
INF=np.inf
PITCH=.160*1277/1090
def new_chain(level=1,shift=0.,pitch=PITCH):
 out=[]
 for route in ['short','high']:
  b,c,v,w=problem(route,level,True)
  x=b[0].x+shift
  bs=[replace(b[0],x=x-j*pitch)for j in [2,1,0]]+b[1:]
  cs=[c[0],c[0]]+c
  vv=np.vstack([v[0]-[2*pitch,0.],v[0]-[pitch,0.],v])
  d=lay(bs,vv)
  out.append((d,cs,w[1:]))
 return out
def prep(raw,ea=EA):
 d,c,w=raw
 K,S,B=assemble(d,c,ea)
 A=d['A'];r=d['r'];L=d['L']
 u=w/np.linalg.norm(w);t=u/r[3:]
 return dict(A=A,r=r,L=L,B=B,S=S,T=S[3:,3:],u=u,t=t,C=c)
def solve_shunts(S,allow):
 # Min over compatible terminal forces. Min f'S f + 2 f'b per column.
 # Returns positive coefficients on active tensile shunts (last is nearest trunk).
 n=len(S)-1
 x=np.zeros(n)
 if n==0:return x
 ix=list(range(n))
 # First try all, then all proper faces if required. 3 shunts at most.
 for active in product([True,False],repeat=n):
  m=np.array(active)
  if not np.all(m|allow):continue
  x*=0
  if m.any():x[m]=np.linalg.solve(S[:-1,:-1][m][:,m],-S[:-1,-1][m])
  if np.all(x[allow]>=-1.e-10):
   g=S[:-1,:-1]@x+S[:-1,-1]
   if np.all(g[~m]>=-1.e-12*abs(S).max()):return x.copy()
 raise RuntimeError('no consistent set of terminal shunts')
def modify(p,kd=INF,ks=INF,end='bone',ea=EA,side=EA,kt=0.,xtra=None):
 # kd backs the unforced terminal gap, ks the two more caudal gaps.
 # xtra is a condensed scalar compliance along S2's forward face
 # replacing the entire S2-S3 pair. Units m/N.
 L,r,B=p['L'],p['r'],p['B']
 Z=B[:4,:4].copy()
 Z[3,3]+=L[3]/kt if kt>0 else p['S'][3,3]-B[3,3]
 e=np.array([0. if end=='bone' else L[0]/side,L[1]/side,L[2]/ea])
 if xtra is not None:
  # S1-S2 is horizontal
  assert abs(p['A'][1,2+4]+1.)<1.e-10
  Z[1,1]+=xtra-p['C'][1][2,2]
  end='two'
 e=e+np.array([0. if k in [0,INF]else arm**2/k for arm,k in zip(r,[ks,ks,kd])])
 Z[np.arange(3),np.arange(3)]+=e
 start={'none':3,'one':2,'two':1,'ordinary':0,'bone':0}[end]
 if kd==0:start=3
 if ks==0:start=max(start,2)
 allow=np.array([end!='bone',True,True])
 x=np.zeros(3);x[start:]=solve_shunts(Z[start:,start:],allow[start:])
 cut=-x@Z[:3,3]
 bb=Z[3,3]-cut
 assert 0.<bb<=Z[3,3]+1.e-18
 g=Z@np.r_[x,1.]
 assert abs(g@np.r_[x,1.]-bb)<1.e-14
 T=p['T'].copy();T[0,0]=bb
 return T,x,cut
def state(p,kd,ks,end,ea=EA,side=EA,kbg=0.,xtra=None):
 T,x,cut=modify(p,kd,ks,end,ea,side,xtra=xtra)
 r=p['r'][3:];C=T/np.outer(r,r)
 u=p['u']
 if kbg>0:
  C=np.linalg.solve(np.eye(len(C))+kbg*C,C)
 y=C@u
 # Fixed set valid for positive first traction, also audit every trunk traction.
 t=(u-kbg*y)/r
 return u@y,y,x,min(t),cut
def assess(ps,kd,ks=INF,end='bone',ea=EA,side=EA,kbg=0.,pair=(None,None)):
 a,b=[state(p,kd,ks,end,ea,side,kbg,x) for p,x in zip(ps,pair)]
 assert min(a[3],b[3])>=-1e-9
 return dict(gain=a[0]/b[0],peak_ratio=abs(b[1]).max()/abs(a[1]).max(),short=a[0],high=b[0],nearest_short=a[2][2],nearest_high=b[2][2],distal_short=a[2][0],distal_high=b[2][0],cut_short=a[4],cut_high=b[4],min_tension=min(a[3],b[3]))
def root(ps,ks=INF,end='bone',ea=EA,side=EA,kbg=0.,pair=(None,None)):
 def f(k):return assess(ps,k,ks,end,ea,side,kbg,pair)['gain']-1
 if f(0.)>=0:return 0.
 if f(INF)<=0:return np.nan
 return 10**brentq(lambda u:f(10**u),-5.,17.)
def compare():
 ps=list(map(prep,new_chain()))
 k=np.r_[0.,10**np.linspace(3.,10.,141),INF]
 rows=[]
 for end in ['none','one','two','ordinary','bone']:
  for i in k: rows.append(dict(end=end,kd=i,**assess(ps,i,end=end)))
 d=pd.DataFrame(rows);save(d,'remote')
 a=d.pivot(index='kd',columns='end',values='gain')
 print(a.iloc[[0,41,61,81,101,-1]].round(6).to_string())
 t=[dict(end=e,threshold=root(ps,end=e),open=a[e].iloc[0],locked=a[e].iloc[-1])for e in a.columns]
 save(pd.DataFrame(t),'remote_crossings')
 print(t)
 f3=(a.bone-a.ordinary).abs()
 res=dict(F1=(a.iloc[0].max()-a.iloc[0].min())<1e-10,F2=a['one'].iloc[0]<1.<a['one'].iloc[-1],F3=f3.max()<=.05,max_gain_change=float(f3.max()),max_gain_k=str(f3.idxmax()),max_change_detached=float((a.bone-a.two).abs().max()),trunk_to_S1=root(ps,end='one'),unfused=root(ps,end='ordinary'),fused=root(ps,end='bone'))
 write('F_score',res);print(res)
def analytic():
 # Threshold for the local identical-post experiment. d(m)=A*m/(1+B*m).
 a=[]
 from scipy.optimize import brentq
 for level in (0,1,2):
  data=dataset(level)
  p=[]
  for d,c,w in data:
   T=w/np.linalg.norm(w)/d['r']
   X=np.r_[0,0,d['u'][0]]
   C=c[0]
   original=T@assemble(d,c)[1]@T
   p.append((original,T[0]**2*(X@C[:,0])**2/C[2,2],C[0,0]/C[2,2]))
  def g(m):
   l,h=[y-k*m/(1+b*m) for y,k,b in p]
   return l/h
  r=brentq(lambda m:g(m)-1.,0.,5.)
  a.append(dict(level=level,minimum_multiple=r,g05=g(.5),g1=g(1.),base_short=p[0][0],A_short=p[0][1],B_short=p[0][2],base_high=p[1][0],A_high=p[1][1],B_high=p[1][2]))
 save(pd.DataFrame(a),'pair_root')
 print('m*',a[1]['minimum_multiple'])
if __name__=='__main__':compare();analytic()

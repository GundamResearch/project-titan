"""Shared flexible spines coupled by tension links.
Dimension conventions: cuts (joint rotations) N, guides N+1, link length N.
Material tangent only in the limit of taut links. No prestress-induced stiffness.
"""
from __future__ import annotations
from theory import *
from scipy.interpolate import PchipInterpolator
from scipy.optimize import nnls
from scipy.linalg import eigh
from functools import lru_cache
from itertools import product
@lru_cache(None)
def interp(taper):
 f=pd.read_csv(RES/'solid_h27.csv')
 df=f[(abs(f.taper-taper)<1e-6)&(f.level==2)].sort_values('height_m')
 return PchipInterpolator(df.height_m,df[['cx','cy','cz']],axis=0,extrapolate=False)
def compliance(d,model='elastic',E=EB,w=WW,ap=AP,q=RED):
 d=np.array(d)
 if model in ['prism','taper']:
  val=interp(1. if model=='prism'else 98/76)(d)
  assert np.isfinite(val).all(),(model,d.min(),d.max())
  return val
 if model=='rigid':return np.zeros((len(d),3))
 ax=E*q*w*ap
 c=np.column_stack([4*d**3/(ax*ap**2),4*d**3/(ax*w**2),d/ax])
 if model=='horizontal':c[:,1:]=0.
 if model=='shear':c[:,:2]+=d[:,None]/(ax/(2*1.3)*(5/6))
 return c
def line_geometry(b,high=True,route=None,base=.34,region='trunk'):
 if route is None:route=path(b,.85,.90 if high else 0.)
 sel={'trunk':slice(0,b['nd']+1),'neck':slice(b['nd'],None),'all':slice(None)}[region]
 ts=route['tips'][sel];roots=b['nodes'][sel].copy();roots[:,2]+=(base*b['h0'])[sel]
 d=np.maximum(ts[:,2]-roots[:,2],0.);axis=b['nodes'][sel]
 co=(axis[1:]+axis[:-1])/2
 vec=np.diff(ts,axis=0);L=np.linalg.norm(vec,axis=1);U=vec/L[:,None]
 arm=np.cross(ts[1:]-co,U);n=len(L)
 # material displacement projected onto each segment
 D=(np.diff(np.eye(n+1),axis=0)[:,:,None]*U[:,None,:]).reshape(n,3*(n+1))
 return d,L,D,arm,ts,roots
def net(b,high=True,model='horizontal',region='trunk',EA=540000.,base=.34,route=None,topology='shared',**kw):
 d,L,D,arm,ts,roots=line_geometry(b,high,route,base,region)
 n=len(L);C=compliance(d,model,**kw)
 assert min(d)>=0
 flex=(D*C.ravel())@D.T
 if topology=='independent':flex=np.diag(np.diag(flex))
 S=np.diag(L/EA)+flex
 R=np.diag(arm[:,1]);K=R.T@np.linalg.solve(S,R)
 if topology=='sliding':K=np.outer(arm[:,1],arm[:,1])/S.sum()
 return dict(d=d,L=L,D=D,R=R,K=K,S=S,C=C,arm=arm,tips=ts,roots=roots)
def modes(n):return np.sin(np.pi*np.outer(np.arange(1,n+1),np.arange(1,n+1))/(n+1))*np.sqrt(2./(n+1))
def energies(k):
 P=modes(len(k))
 return np.diag(P.T@k@P)
def unilateral(net,q,bias):
 """Complementarity solution for tension-only links.
 At zero angle specified equilibrium tension is bias. Right-hand side is the
 change in compatible length plus the rest offset S @ bias.
 """
 S=net['S'];R=net['R'];L=np.linalg.cholesky(S);b=S@bias+R@q
 tension,norm=nnls(L.T,np.linalg.solve(L,b),maxiter=500)
 gap=S@tension-b
 assert gap.min()>-1e-7 and np.max(abs(gap*tension))<1e-5
 return tension,R.T@(tension-bias),gap
def frame_check(b,high,subdivisions=3):
 """Independent primal assembly of 2-D Euler-Bernoulli posts: AP translation and rotation at each free node."""
 g=net(b,high,'horizontal');n=len(g['L']);r=2*subdivisions
 A=np.zeros((r*(n+1),r*(n+1)));D=g['D'][:,::3]
 U=np.zeros((n,len(A)));U[:,r-2::r]=D
 for i,d in enumerate(g['d']):
  h=d/subdivisions
  elem=EB*RED*WW*AP**3/(12*h**3)*np.array([[12,6*h,-12,6*h],[6*h,4*h*h,-6*h,2*h*h],[-12,-6*h,12,-6*h],[6*h,2*h*h,-6*h,4*h*h]])
  for j in range(subdivisions):
   if j==0:A[i*r:i*r+2,i*r:i*r+2]+=elem[2:,2:]
   else:
    loc=i*r+2*(j-1);A[loc:loc+4,loc:loc+4]+=elem
 k=np.diag(540000./g['L']);R=g['R']
 M=A+U.T@k@U
 V=np.linalg.solve(M,-U.T@k@R)
 Ke=R.T@k@(R+U@V)
 return np.linalg.norm(Ke-g['K'])/np.linalg.norm(g['K'])
def main():
 lock=ROOT/'history/freeze_v2/LOCK.json'
 assert digest(lock)=='2eb11f39aff8f98b2b62711ff7910cf9e96ecf18bd7ce0ae37d1313dcd391947'
 for n,h in read_json(lock)['files'].items():assert digest(lock.parent/n)==h
 b=read_basis();rows=[]
 for reg,model,topo,equal in product(['trunk','neck','all'],['rigid','horizontal','elastic','shear','prism','taper'],['shared','independent','sliding'],[False,True]):
  a=net(b,False,model,reg,topology=topo)
  c=net(b,True,model,reg,topology=topo)
  ratio=a['L'].sum()/c['L'].sum() if equal else 1.
  if equal:c=net(b,True,model,reg,EA=540000*ratio,topology=topo)
  lo=energies(a['K']);hi=energies(c['K'])
  for j,(x,y)in enumerate(zip(lo,hi)):
   rows.append(dict(region=reg,model=model,topology=topo,equal_volume=equal,mode=j+1,k_low=x,k_high=y,gain=y/x if x>1e-7 else np.nan,area_ratio=ratio))
 df=pd.DataFrame(rows);csvout(df,RES/'modal_network.csv')
 s=df.query("region=='trunk' and topology=='shared' and equal_volume==False")
 z=s.pivot(index='mode',columns='model',values='gain')
 print(z.round(4).to_string());p=z.horizontal
 fp=np.array([frame_check(b,v,j)for v in (False,True)for j in (1,2,4,8)])
 assert max(fp)<1e-8
 f=dict(F1a=bool(p.iloc[0]>1.5),F1b=bool(p.iloc[-1]<.8),F1c=bool(np.any(p.iloc[0:7]<1.)and p.iloc[0]>1.),
 F2a=bool(z.prism.iloc[0]>1 and z.prism.iloc[-1]<1),F2b=bool(z.taper.iloc[0]>1 and z.taper.iloc[-1]<1),primal_relative_norm=fp)
 save_json(RES/'mechanics_forecast.json',f);print(f)
 # Extra stress tests. Vary width, root, elastic modulus, area/length, and base alignment.
 extra=[]
 for w,e,ea,bas,ap in product([.02,.04,.07],[8e9,14e9,20e9],[50e3,150e3,540e3,1200e3,2400e3],[.15,.34,.5],[AP*.75,AP,AP*1.25]):
  k=[net(b,h,'shear',EA=ea,w=w,E=e,base=bas,ap=ap)['K']for h in [False,True]]
  ratio=energies(k[1])/energies(k[0]);ev=eigh(k[1],k[0],eigvals_only=True)
  extra.append(dict(width_m=w,E_GPa=e/1e9,EA_kN=ea/1000,base=bas,AP_m=ap,first=ratio[0],last=ratio[-1],any_lower=(ev.min()<1),any_higher=(ev.max()>1),min_eig=ev.min(),max_eig=ev.max(),crossover=bool(ratio[0]>1>ratio[-1])))
 ex=pd.DataFrame(extra);csvout(ex,RES/'network_ranges.csv');print('reverse',ex.crossover.mean(),ex.groupby('EA_kN').crossover.mean().to_dict())
 # nonlinear cable behavior. Positive and negative modal loading, secant at finite amplitude
 nl=[]
 for h in [False,True]:
  a=net(b,h,'prism')
  for amp,t0,k in product([.05,.25,1.,3.],[0.,1000.,5000.,16200.],[1,2,4,8,13]):
   p=modes(13)[:,k-1];ang=p*np.radians(amp)/np.abs(p).max();bias=np.full(13,t0)
   for sign in [-1.,1.]:
    u=ang*sign;t,m,gap=unilateral(a,u,bias)
    nl.append(dict(high=h,amp_deg=amp,preload_N=t0,mode=k,sign=sign,engaged=(t>.0001).sum(),peak_N=t.max(),secant=u@m/(u@u),tangent=u@a['K']@u/(u@u)))
 csvout(pd.DataFrame(nl),RES/'unilateral.csv')
if __name__=='__main__':main()
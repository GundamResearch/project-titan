"""Exact envelopes for a passive, unloaded distal continuation with a single AP input."""
from transfer import *
from scipy.linalg import solve
def full(p,kd,ks,end,ea=EA,side=EA,kbg=0.):
 # Direct primal solve, independently assembled including terminal degrees of freedom.
 r=p['r'];u=p['u'];A=p['A'];L=p['L']
 lk=L/np.r_[side,side,ea,np.repeat(EA if len(r)==12 else ea,len(r)-3)]
 lk[3:]=np.diag(p['T'])-np.diag(p['B'])[3:]
 if end=='bone':lk[0]=0.
 start={'bone':0,'ordinary':0,'two':1,'one':2,'none':3}[end]
 # Full displacement solution from compatibility, virtual work and root restraints.
 # q = [12 rotations, 44 retained face coordinates]. Use condensed physical flexibility.
 Afull=A[start:]
 Z=np.diag(lk[start:])
 for j,c in enumerate(p['C']):
  z=Afull[:,4*j:4*j+4]
  Z+=z@c@z.T
 R=np.diag(r[start:])
 K=R@solve(Z,R,assume_a='pos')
 q=np.r_[ks,ks,kd,np.repeat(kbg,len(r)-3)][start:]
 free=np.isfinite(q)
 K=K[free][:,free]+np.diag(q[free])
 y=np.zeros(len(q));f=np.r_[np.zeros(3),u][start:]
 y[free]=solve(K,f[free],assume_a='pos')
 t=solve(Z,R@y,assume_a='pos')
 react=t*r[start:]-f
 res=max(abs(react[free]+q[free]*y[free]))
 return y[-len(u):],t,res
def check(ps):
 out=[]
 for tag,p in zip(['short','high'],ps):
  for kd,ks,kbg,end in product([0.,1.2e5,1.2e6,INF],[0.,3.e5,INF],[0.,2.e5],['bone','ordinary','two','one','none']):
   score,y,x,t,cut=state(p,kd,ks,end,kbg=kbg)
   u,z,res=full(p,kd,ks,end,kbg=kbg)
   if end!='bone':assert min(z)>-1.e-9
   else:assert min(z[1:])>-1.e-9
   gap=np.linalg.norm(u-y)/np.linalg.norm(y)
   comp=abs(score/(p['u']@u)-1)
   out.append(dict(state=tag,kd=kd,ks=ks,kbg=kbg,end=end,relative_error=gap,work_error=comp,residual=res))
 a=pd.DataFrame(out);save(a,'dual_check')
 print('max relative rotation error',a.relative_error.max(), 'residual',a.residual.max())
 assert a.relative_error.max()<2.e-8
def coeff(p,limit='bone',ea=EA,side=EA,ks=INF,attached=None):
 # W=a-c*k/(k+d), with a for k=0 and c the full reduction.
 if limit=='limp':limit='one'
 if limit=='fixed':attached=0.
 if limit=='fixed':limit='two'
 a=state(p,0.,ks,limit,ea,side,xtra=attached)[0]
 b,_,x,_,_=state(p,INF,ks,limit,ea,side,xtra=attached)
 d=-p['r'][2]**2*x[2]/p['B'][2,3] if x[2]>0 else 1.
 assert d>0
 return np.array([a,a-b,d])
def wval(r,k):
 a,c,d=r
 return a-c if np.isinf(k)else a-c*k/(k+d)
def crossing(a,b,peak=1.):
 # Denominators positive over k>=0. Inspect every real nonnegative root.
 x,y,d=a;h,j,z=b;D=x-peak*h
 u=np.array([D-y+peak*j,D*(d+z)-y*z+peak*j*d,D*d*z])
 r=np.roots(u)
 return sorted([float(t.real)for t in r if abs(t.imag)<1.e-7*max(abs(t.real),1.)and t.real>0.])
def bounds(ps):
 # Stiffer terminal in the short state minimizes the gain. Reverse for the upper bound.
 options=dict(lower=('fixed','limp'),upper=('limp','fixed'),bridge=('bone','bone'),ordinary=('ordinary','ordinary'),first_only=('limp','limp'),two=('two','two'))
 out=[];curves=[]
 for key,(l,h)in options.items():
  a,b=coeff(ps[0],l),coeff(ps[1],h)
  rr=crossing(a,b)
  out.append(dict(bound=key,short_end=l,high_end=h,a_s=a[0],c_s=a[1],d_s=a[2],a_h=b[0],c_h=b[1],d_h=b[2],nroot=len(rr),first=rr[0] if len(rr) else np.nan,second=rr[1] if len(rr)>1 else np.nan,locked=(a[0]-a[1])/(b[0]-b[1])))
  for k in np.r_[0.,10**np.linspace(2,10,161),INF]:
   g=wval(a,k)/wval(b,k)
   curves.append(dict(bound=key,kd=k,gain=g))
   if key in ('bridge','ordinary','two'):
    ref=assess(ps,k,end=l)['gain']
    assert np.isclose(g,ref,rtol=1.e-11,atol=0.)
 d=pd.DataFrame(out);save(d,'one_port_bounds');save(pd.DataFrame(curves),'one_port_curves')
 print(d[['bound','first','nroot','locked']].round(5).to_string(index=False))
 tab=pd.DataFrame(curves).pivot(index='kd',columns='bound',values='gain')
 assert np.all((tab['lower']<=tab.min(axis=1)+1.e-13)&(tab.upper>=tab.max(axis=1)-1.e-13))
def mapped():
 rows=[]
 tests=pd.read_csv(O/'H_scales.csv').query("variant=='primary' and direction=='ventral'")
 reg=pd.read_csv(O/'H_pairs.csv').query("variant=='primary' and direction=='ventral'").set_index('animal')
 base=new_chain()
 p=prep(base[1])
 for f,target,delta,method in product(tests.itertuples(),['mass_length','mass','length3'],np.linspace(0.,.99,100),['uniform','proximal']):
  total=getattr(f,target)
  k=total*delta
  den=p['r'][2]**2/(total-k)-p['B'][2,2]
  ea=p['L'][2]/den if den>0 else np.nan
  if not np.isfinite(ea):
   rows.append(dict(animal=f.animal,scale=target,total=total,fraction=delta,method=method,possible=False));continue
  assert np.isclose((p['r'][2]**2/(p['L'][2]/ea+p['B'][2,2])+k)/total,1.)
  chain=ea if method=='uniform'else EA
  ps=[prep(r,chain) for r in base]
  for end,bg in product(['bone','ordinary','one','none'],[0.,1.]):
   kbg=k*bg/reg.loc[f.animal,'ratio']
   ans=assess(ps,k,end=end,ea=ea,side=chain,kbg=kbg)
   rows.append(dict(animal=f.animal,scale=target,total=total,fraction=delta,method=method,possible=True,end=end,background=bool(bg),EA_N=ea,kd_Nm_rad=k,kbg_Nm_rad=kbg,**ans))
 d=pd.DataFrame(rows);save(d,'extant_scale')
 e=d.query('possible==True')
 z=e.groupby(['scale','method','end','background']).agg(cases=('gain','size'),ea_min=('EA_N','min'),ea_max=('EA_N','max'),gain_min=('gain','min'),gain_max=('gain','max'),peak_min=('peak_ratio','min'),peak_max=('peak_ratio','max')).reset_index()
 save(z,'extant_limits')
 print('feasible rows',len(e),'unattainable settings',(~d.possible).sum())
 print(z.query('scale=="mass_length" and end=="bone"').round(4).to_string(index=False))
def main():
 ps=list(map(prep,new_chain()))
 check(ps);bounds(ps);mapped()
if __name__=='__main__':main()

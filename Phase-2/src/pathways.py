"""Q. Convex tension-only networks with shared guides. No replacing an unloaded boundary silently.
Positive entry moment extends the D--S1 gap. Axial S3--S2 tie is bilateral in 'bone' only.
"""
from transfer import *
from sweep import raw
from scipy.linalg import solve_triangular as trisol
from scipy.optimize import nnls
from functools import lru_cache
def active(H,c,both,limited,cap):
 # Unrestricted response of the rigid distal tie by a Schur complement.
 n=len(c);x=np.zeros(n)
 if n==0:return x,np.zeros(n,bool),False
 q=int(both)
 def lower(G,v):
  if not len(v):return np.empty(0)
  L=np.linalg.cholesky(G)
  return nnls(L.T,trisol(L,-v,lower=True),maxiter=1000)[0]
 G=H[q:,q:].copy();v=c[q:].copy()
 if q:
  G-=np.outer(H[1:,0],H[1:,0])/H[0,0]
  v-=H[1:,0]*c[0]/H[0,0]
 x[q:]=lower(G,v)
 hi=bool(limited and x[-1]>cap)
 if hi:
  x[-1]=cap
  x[q:-1]=lower(G[:-1,:-1],v[:-1]+cap*G[:-1,-1])
 if q:x[0]=-(c[0]+H[0,1:]@x[1:])/H[0,0]
 free=x>1.e-9
 if hi:free[-1]=False
 if q:free[0]=True
 return x,free,hi
def network(d,cs,m,kd,kbg=0.,slack=0.,link='none',alloc=0.,match=True,end='bone',ks=INF):
 # Let p be the gap-specific tensions, s an optional common additional tension.
 # t=Uv is the vector of total forces on adjacent posts. K0 theta = m - R t.
 A,L,r=d['A'],d['L'],d['r']
 B=A@block_diag(*cs)@A.T
 k=np.r_[ks,ks,kd,np.full(9,kbg)]
 h=k==0
 if h.any():assert np.all(m[h]>=0)
 g=np.zeros(12)
 if alloc>0:
  start,stop={'trunk':(3,12),'first2':(2,4),'first4':(2,6),'sacral':(1,5),'long':(1,12)}[link]
  g[start:stop]=1.
 U=np.column_stack([np.eye(12),g]) if g.any()else np.eye(12)
 stiff=EA*(1.-g*alloc if match else np.ones(12))
 compliance=L/stiff
 gap=slack*L
 if end=='bone':compliance[0]=gap[0]=0
 if g.any():
  stiff=np.r_[stiff,EA*alloc]
  compliance=np.r_[compliance,g@L/stiff[-1]]
  gap=np.r_[gap,slack*(g@L)]
 # Eliminate each exact moment equation before any constitutive solve.
 ki=np.divide(1.,k,out=np.zeros_like(k),where=k>0.)
 J=U.T@np.diag(r*ki)
 H=U.T@(B+np.diag(ki*r*r))@U+np.diag(compliance)
 b=np.zeros(len(H));b[:12][h]=m[h]/r[h]
 T=np.eye(len(b))[:,np.r_[~h,bool(g.any())]if g.any()else ~h]
 bound=np.where(h&(g>0))[0]
 ub=INF
 if g.any():
  T[:12,-1]=-h.astype(float)*g
  if len(bound):
   limiting=bound[np.argmin(b[bound])];ub=b[limiting]
 G=T.T@H@T
 c0=T.T@(H@b-J@m);c=c0+T.T@gap
 x,free,hi=active(G,c,end=='bone' and k[0]>0,g.any() and len(bound)>0,ub)
 dx=np.zeros(len(x))
 if hi:dx[-1]=ub
 if free.any():
  dx[free]=np.linalg.solve(G[np.ix_(free,free)],-(c0+G@dx)[free])
 def recover(x,gap):
  p=b+T@x
  t=U@p
  y=(m-r*t)*ki
  y[h]=(B@t+compliance[:12]*p[:12]+gap[:12])[h]/r[h]
  def dual():return U.T@(B@t-r*y)+compliance*p+gap
  if hi:y[limiting]+=dual()[-1]/r[limiting]
  return y,t,p,dual()
 y,t,p,grad=recover(x,gap)
 dy,dt,dp,dgrad=recover(dx,gap*0.)
 balance=abs(m-t*r-np.where(np.isinf(k),0.,k)*y)
 net=float(balance[~np.isinf(k)].max(initial=0.))
 ir=1 if end=='bone'else 0
 neg_f=max(0.,-min(p[ir:]))
 neg_gap=max(0.,-min(grad[ir:]))
 comp=max(abs(grad*p))
 assert net<1.e-7 and neg_f<1.e-6 and neg_gap<1.e-10 and comp<1.e-7,(net,neg_f,neg_gap,comp,kbg,kd)
 if ir:assert abs(grad[0])<1.e-10
 ksafe=np.where(np.isfinite(k),k,0.)
 W=y@m;WT=dy@m;E=t@B@t+np.dot(compliance,p*p)+ksafe@(y*y)
 energy=abs(E+p@gap-W)
 assert energy<1.e-6*max(W,.001) and WT>0.,(energy,m)
 assert abs(dt@B@dt+np.dot(compliance,dp*dp)+ksafe@(dy*dy)-WT)<1.e-6*max(WT,.001)
 strain=(p/stiff)[ir:]
 return dict(work=W,tangent=WT,post=t@B@t,energy2=E,slack_product=p@gap,peak_deg=np.rad2deg(max(abs(y[3:]))),entry_deg=np.rad2deg(y[2]),strain=max(strain),n_slack=int((p[ir:12]<=1.e-8).sum()),nearest=float(t[2]),additional=float(p[-1])if len(p)>12 else 0.,upper_active=hi,min_force_slack=min(abs(np.minimum(p[ir:]/EA,grad[ir:]))),balance=net,energy_err=energy,kkt=comp,clearance_viol=neg_gap)
@lru_cache(None)
def M0():
 _,_,w=mounting()
 return np.r_[0.,0.,w]
def response(frame,kd,kbg=0.,drive=0.,fraction=.02,slack=0.,link='none',alloc=0.,match=True,end='bone',fd=False):
 m=M0().copy()*fraction;m[2]*=drive
 rows=[]
 for d,c,w in raw(frame):
  def work(z):return network(d,c,m*z,kd,kbg,slack,link,alloc,match,end)
  v=work(1.)
  if fd:
   step=1.e-5
   e=((work(1+step)['work']/(1+step)-work(1-step)['work']/(1-step))/(2*step))/v['tangent']-1.
   v['tangent_check']=e
  rows.append(v)
 a,b=rows
 label=dict(frame=frame,kd=kd,kbg=kbg,entry_load=drive,scale=fraction,slack=slack,route=link,fraction_EA=alloc,volume_match=match,end=end,secant=a['work']/b['work'],gain=a['tangent']/b['tangent'],peak_ratio=b['peak_deg']/a['peak_deg'])
 label['within']=max(z['strain']for z in rows)<=.01 and max(z['peak_deg']for z in rows)<=2
 for pref,r in zip(['short','high'],rows):
  label.update({pref+'_'+k:v for k,v in r.items()})
 return label
def diagnostics(a):
 cols=['balance','energy_err','kkt','clearance_viol','tangent_check']
 return {k:float(np.nanmax(abs(a[['short_'+k,'high_'+k]].to_numpy())))for k in cols}
def assess_drive():
 rows=[]
 for j,k,e in product([0,22,36,30],[0.,1.e5,196859.39851677435,1.2e6,INF],['bone','ordinary']):
  for d in np.linspace(0,1.5,61):
   v=response(j,k,drive=d,end=e,fd=(d==1.))
   if d==0:assert abs(v['gain']-assess(list(map(prep,raw(j))),k,end=e)['gain'])<1.e-8
   rows.append(v)
 a=pd.DataFrame(rows);save(a,'Q_entry')
 print(a.query('frame==0 and end=="bone" and entry_load in [0,1]')[['kd','entry_load','gain','peak_ratio','high_nearest','within']].round(5).to_string(index=False))
 return diagnostics(a)
def assess_slack():
 rows=[]
 for j,k,b,drive,scale,gap in product([0,22,36,30],[0.,1.e5,196859.39851677435,1.2e6,INF],[0.,5.e4,2.e5,1.e6],[0.,1.],[.005,.02,.05],[0.,.001,.005,.01]):
  rows.append(response(j,k,b,drive,scale,gap,fd=True))
 a=pd.DataFrame(rows);save(a,'Q_slack')
 print(a.query('frame==0 and kd==1200000 and kbg==200000 and entry_load==0 and scale==.02')[['slack','secant','gain','short_n_slack','high_n_slack','short_strain','high_strain','within']].round(6).to_string(index=False))
 return diagnostics(a)
def assess_route():
 rows=[]
 for j,k,load,route,b,gap in product([0,22],[0.,2.e5,1.2e6,INF],[0.,1.],['trunk','first2','first4','sacral','long'],[0.,2.e5],[0.,.001]):
  base=response(j,k,b,load,.02,gap)
  for share,keep in product([.25,.5,.75],[False,True]):
   v=response(j,k,b,load,.02,gap,route,share,keep,fd=True)
   rows.append(dict(**v,base=base['gain'],difference=v['gain']-base['gain']))
 t=pd.DataFrame(rows);save(t,'Q_route')
 print(t.query('frame==0 and kd==1200000 and kbg==0 and slack==0 and fraction_EA==.5 and volume_match==True')[['entry_load','route','base','gain','high_additional','within']].round(4).to_string(index=False))
 return diagnostics(t)
def main():
 out={name:fun()for name,fun in [('drive',assess_drive),('slack',assess_slack),('route',assess_route)]}
 print(out)
 write('Q_audit',out)
if __name__=='__main__':main()

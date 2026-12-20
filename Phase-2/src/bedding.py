"""End outlines as hypothetical planar foundations. No anatomical joint or material inference.
N, mm and radians in the layer. Chain works are expressed in J, its moments in N m.
"""
from functools import lru_cache
from itertools import product
import numpy as np,pandas as pd
from scipy.optimize import brentq
from ark_outline import oriented
from sections import O,save
from engagement import coeff,breaks,M0
INF=np.inf
H=.02
SCALES=(1.,1.5,(160*1277/1090)/92)
@lru_cache(180)
def make(key,edge,scale,off=0.,roll=0.,crop=0.,th=240,bar=85):
 m=oriented(th)[key]
 if crop>0:
  from scipy.ndimage import distance_transform_edt
  m=distance_transform_edt(m)>crop*bar/10.
 y,z=np.nonzero(m)
 s=scale*10./bar
 a=np.radians(roll)
 zz=((z-z.mean())*np.cos(a)+(y-y.mean())*np.sin(a))*s
 zz-=off*(np.ptp(zz)+s)
 t,n=np.unique(zz if edge=='dorsal' else -zz,return_counts=True)
 return t,n*s**2
def reaction(z,a,lam,t,g,d):
 # θ=t≥0. Uniform initial compression d, or clearance g, never both positive.
 # F = κ Σ [d + t z - g - u]+ dA. At t=0 an axial load κ A d is present.
 # Balance F - κ A d = κ λ A u, u>0 is separation. Return response per unit κ.
 assert g*d==0. and t>=0 and lam>=0
 A=a.sum();p=d+t*z-g
 if np.isinf(lam):u=0.
 elif not d and not lam:u=max(0.,p[-1])
 elif not d and p[-1]<=0:u=0.
 else:
  def fun(x):return a@np.maximum(p-x,0.)/A-d-lam*x
  u=brentq(fun,min(0.,p[0]-d)-.01,max(0.,p[-1])+.01,xtol=5.e-16)
 e=np.maximum(p-u,0.)
 act=e>0
 N=a@e
 err=abs(N-A*(d+lam*u)) if np.isfinite(lam) else 0.
 moment=(a*z)@(e-d)
 area=a[act].sum()
 kz=0. if not area else a[act]@(z[act]**2)-(a[act]@z[act])**2/(area+lam*A)
 assert moment>=-1.e-5 and err<1.e-7
 return dict(u=u,moment=max(0.,moment),normal=N,act=area/A,tangent=kz,eq_error=err)
def geom():
 yield 'native',{}
 for k,seq in [('off',[-.15,.15]),('roll',[-8.,8.]),('crop',[3.,6.]),('th',[190,252]),('bar',[84,86])]:
  for x in seq:yield k+'_'+str(x),{k:x}
def static(K,phi):
 rows=[]
 for key,edge,scale,(tag,kw) in product('CF',['dorsal','ventral'],SCALES,geom()):
  z,a=make(key,edge,scale,**kw)
  for lam in (0.,.1,1.,10.,INF):
   r=reaction(z,a,lam,1.,0.,0.)
   u=r['u']
   energy=a@(np.maximum(z-u,0.)**2)+(0. if np.isinf(lam) else lam*u*u*a.sum())
   I=a@(z*z)
   pre=I-(a@z)**2/(a.sum()*(1.+lam))
   assert abs(energy-r['moment'])/I<1.e-11
   assert abs(r['tangent']-r['moment'])/I<1.e-11
   rows.append(dict(panel=key,closing=edge,scale=scale,case=tag,lam=lam,area=a.sum(),z_max=z.max(),I=I,pre_I=pre,
    I_eff=r['moment'],share=r['moment']/I,active=r['act'],u_per_rad=u,need_pre=K*1000/pre,need=K*1000/r['moment']if lam else INF,hard_gap_mm=phi*z.max(),pixel_native=phi*z.max()/scale*kw.get('bar',85)/10))
 df=pd.DataFrame(rows)
 d=df.query("case=='native' and lam>0")
 for _,p in d.groupby(['panel','closing','lam']):
  assert np.ptp(p.need*p.scale**4)<1.e-6
 save(df,'U_inverse')
 print(df.query("case=='native' and scale==1 and lam>=1 and lam!=10")[['panel','closing','lam','area','I','need_pre','need','share','hard_gap_mm','pixel_native']].round(5).to_string(index=False))
 make.cache_clear()
def coupled(z,a,lam,kappa,gap,indent,st):
 D=st['D'];x=H*M0()[2]*st['f_star']
 free=x/D
 def residual(t):
  r=reaction(z,a,lam,t,gap,indent)
  return D*t+kappa*r['moment']/1000-x
 q=brentq(residual,0.,free+1.e-10,xtol=5.e-16)
 r=reaction(z,a,lam,q,gap,indent)
 err=abs(residual(q)/x)
 assert err<1.e-9
 return dict(angle=np.degrees(q),u=r['u'],act=r['act'],N=kappa*r['normal'],res=err,sec=st['U']*H**2+x*q,tan=st['U']*H**2+x**2/(D+kappa*r['tangent']/1000))
def loaded(K):
 grid=[];cuts=[]
 ps=coeff(0)
 for key,edge,scale,lam in product('CF',['dorsal','ventral'],SCALES,[0.,.1,1.,INF]):
  z,a=make(key,edge,scale)
  ref=K*1000/(a@(z*z))
  for mult in [.5,1.,2.,5.,20.,100.]:
   kappa=ref*mult
   def calc(g,d=0.):
    x,y=[coupled(z,a,lam,kappa,g,d,p)for p in ps]
    return dict(sec=x['sec']/y['sec'],tan=x['tan']/y['tan'],N0=kappa*a.sum()*d,angle_s=x['angle'],angle_h=y['angle'],active_s=x['act'],active_h=y['act'],N_s=x['N'],N_h=y['N'],u_s=x['u'],u_h=y['u'],error=max(x['res'],y['res']))
   row=dict(panel=key,closing=edge,scale=scale,lam=lam,mult=mult,kappa=kappa)
   gs=np.unique(np.r_[0.,.005,.01,.02,.03,.04,.05,.075,.10,.125,.15,.2,.25,.4]*scale)
   vals=[calc(t)for t in gs]
   for g,v in zip(gs,vals):grid.append(dict(**row,gap_mm=g,indent_mm=0.,**v))
   for d in [.005,.02,.1,.3]:
    grid.append(dict(**row,gap_mm=0.,indent_mm=d*scale,**calc(0.,d*scale)))
   s=np.array([p['sec']-1. for p in vals])
   roots=[brentq(lambda g:calc(g)['sec']-1,gs[i],gs[i+1],xtol=2.e-13) for i in np.where(s[:-1]*s[1:]<0)[0]]
   cuts.append(dict(**row,zero=s[0]+1.,count=len(roots),first_mm=roots[0]if roots else np.nan,last_mm=roots[-1]if len(roots)>1 else np.nan))
   assert abs(s[-1]+1.-ps[0]['wo']/ps[1]['wo'])<1.e-10
   assert abs(vals[0]['sec']-vals[0]['tan'])<1.e-10
   assert abs(calc(0.,.3*scale)['sec']-1.)<1.e-10 if mult==1 else True
 a=pd.DataFrame(grid);b=pd.DataFrame(cuts)
 save(a,'U_contact');save(b,'U_cross')
 print('states',len(grid),'max error',a.error.max(),'brackets',b['count'].value_counts().to_dict())
 print(b.query("scale==1 and lam==1 and mult>2").round(6).to_string(index=False))
def matrix_check():
 # Compare closed-form sectional integral to a direct matrix condensation with nonuniform cell areas.
 rows=[]
 for (key,edge,lam,g,d) in product('CF',['dorsal','ventral'],[0.,.1,1.,100.],[0.,.01],[0.,.004,.1]):
  if g*d>0:continue
  z,a=make(key,edge,1.)
  t=.001234
  v=reaction(z,a,lam,t,g,d)
  mask=(d+t*z-g-v['u'])>0.
  B=np.column_stack([z,-np.ones_like(z)])
  K=(B[mask].T*a[mask])@B[mask];K[1,1]+=lam*a.sum()
  Q=np.array([0.,0.])
  if mask.any():
   Q+=B[mask].T@a[mask]*(d-g)
   Q-=B.T@a*d
   tt=K[0,0]-K[0,1]*K[1,0]/K[1,1]
   w=K@np.array([t,v['u']])+Q
  else:tt=0.;w=np.zeros(2)
  eps=1.e-9
  der=(reaction(z,a,lam,t+eps,g,d)['moment']-reaction(z,a,lam,t-eps,g,d)['moment'])/(2*eps)
  I=a@(z**2)
  rows.append(dict(panel=key,closing=edge,lam=lam,gap=g,indent=d,err_moment=abs(w[0]-v['moment'])/(I*t),err_normal=abs(w[1])/(a.sum()*t*np.ptp(z)),err_tangent=abs(tt-v['tangent'])/I,err_fd=abs(der-tt)/I))
 a=pd.DataFrame(rows)
 print(a.filter(like='err').max())
 assert a.filter(like='err').max().max()<1.e-6
 save(a,'U_check')
if __name__=='__main__':
 from driven import envelope
 K=envelope(coeff(0))['cut0'];phi=np.radians(breaks(0,0.,H,0.,INF,'-')['first_deg'])
 print('inverse K, angle',K,np.degrees(phi))
 static(K,phi);matrix_check();loaded(K)

"""N. Absolute checks on infinitesimal load patterns, never an anatomical load limit."""
from transfer import *
from sweep import GEOS,geometry,default,portable,weights,raw
from scipy.linalg import solve
def test(p,kd,ea,side,M,kbg=0.,ks=INF,end='bone'):
 T,x,cut=modify(p,kd,ks,end,ea,side)
 r=p['r']
 R=r[3:]
 C=T/np.outer(R,R)
 y=solve(np.eye(9)+kbg*C,C@M,assume_a='pos')
 t=(M-y*kbg)/R
 assert t.min()>=-1.e-9
 t=np.r_[t[0]*x,t];assert min(t[1:])>-1.e-9
 mod=np.r_[side if end!='bone' else INF,side,ea,np.full(9,side)]
 strain=t/mod
 S=p['B']+np.diag(p['L']/mod)
 theta=(S@t)/r
 assert np.allclose(y,theta[3:],rtol=2.e-8,atol=1.e-10)
 assert np.isclose(theta[2]*kd+r[2]*t[2],0.,atol=1.e-6) if np.isfinite(kd) else abs(theta[2])<1.e-9
 kvec=np.r_[ks,ks,kd,np.full(9,kbg)]
 spring=np.where(np.isfinite(kvec),kvec,0.)
 energy=np.sum(theta**2*spring)+t@S@t
 assert np.isclose(M@y,energy,rtol=1.e-8)
 link=sum(p['L']*t*strain)
 post=t@p['B']@t
 m=max(strain)
 ang=np.rad2deg(abs(y).max())
 entry=abs(np.rad2deg(theta[2]))
 factor=min(.01/m,2/ang)
 return dict(twice_J=energy,post_J=post/2,link_J=link/2,other_J=sum(theta**2*spring)/2,max_kN=max(abs(t))*.001,max_strain=m,trunk_deg=ang,entry_deg=entry,limit=factor,limit_entry=min(factor,2/max(entry,1.e-12)))
def states(j,blend=0.):
 sc=geometry(j)[:288].reshape(2,12,12)[1,0,8]
 return [(prep(d,EA*q),EA*q)for d,q in zip(raw(j),[1.,1.+blend*(sc-1.)])]
def reference():
 out=[];cuts=[]
 w,m=weights();mass=np.load(R/'data/source/mount_basis.npz')['body'][0,0,0]
 for j,blend in product(GEOS,[0.,1.]):
  (s,e0),(h,e)=states(j,blend)
  for label,k in [('open',0.),('crossing',196859.39851677435),('moderate',1.2e6),('locked',INF)]:
   row=dict(frame=j,volume=blend,entry=label,kd=k,EA_high=e)
   low=test(s,k,e0,e0,w[0])
   com=test(h,k,e,e,w[0])
   def sqrtroots(equal):
    def fun(f):
     M=w[1]*(1-f)+w[2]*f
     if equal:M=M/((1-f)*m[0]+f*m[1])
     return test(h,k,e,e,M)['twice_J']/low['twice_J']-1
    x=np.array([0.,.5,1.])
    v=[fun(t)for t in x]
    # Unnormalized difference is quadratic. Undo equal-mass rescaling first.
    v=np.array(v)*(np.interp(x,[0,1],m)**2 if equal else 1.)
    root=np.roots(np.polyfit(x,v,2))
    r=sorted(float(a.real)for a in root if abs(a.imag)<1.e-7 and 0<=a.real<=1.)
    assert all(abs(fun(a))<1.e-8 for a in r)
    return r
   a,b=sqrtroots(0),sqrtroots(1)
   cuts.append(dict(**row,n_native=len(a),root_native=a[0]if a else np.nan,second_native=a[1]if len(a)>1 else np.nan,n_equal=len(b),root_equal=b[0]if b else np.nan,second_equal=b[1]if len(b)>1 else np.nan,common=low['twice_J']/com['twice_J']))
   v=default();v[5]=1.e-18 if k==0 else 1.e22 if np.isinf(k)else k;v[13]=blend
   for f in [0.,.10,.55,1.]:
    hf=(1-f)*m[0]+f*m[1];M=(1-f)*w[1]+f*w[2]
    native=test(h,k,e,e,M);equal=test(h,k,e,e,M/hf)
    r=dict(**row,fill=f,mass_low_kg=mass,mass_native_kg=mass*hf)
    v[12]=f
    approx=portable(v[:,None],geometry(j))[:,0]
    for i,(u,q) in enumerate([('common',com),('native',native),('equal',equal)]):
     r[u]=low['twice_J']/q['twice_J']
     r['alpha_'+u]=min(low['limit'],q['limit'])
     r['alpha_entry_'+u]=min(low['limit_entry'],q['limit_entry'])
     assert np.isclose(r[u],approx[i],atol=1.e-10,rtol=1.e-8)
    for code,z in [('low',low),('com',com),('nat',native),('eq',equal)]:
     for name,val in z.items():r[code+'_'+name]=val
    out.append(r)
 t=pd.DataFrame(out);c=pd.DataFrame(cuts)
 save(t,'N_load');save(c,'N_cross')
 print(t.query("frame==0 and volume==0 and fill in (0.,1.)")[['entry','fill','common','native','equal','alpha_common','alpha_native','low_max_strain','com_max_strain','low_trunk_deg','com_trunk_deg','com_entry_deg']].round(5).to_string(index=False))
 print(c.query('frame==0 and volume==0')[['entry','root_native','root_equal']].round(5).to_string(index=False))
def extant():
 a=pd.read_csv(O/'extant_scale.csv').query("scale=='mass_length' and possible and end=='bone'")
 u=raw(0);w=weights()[0][0]
 out=[]
 for g in a.itertuples():
  e=g.EA_N;side=e if g.method=='uniform'else EA
  r=[test(prep(x,side),g.kd_Nm_rad,e,side,w,g.kbg_Nm_rad)for x in u]
  assert np.isclose(r[0]['twice_J']/r[1]['twice_J'],g.gain,rtol=2.e-8)
  out.append(dict(method=g.method,background=g.background,animal=g.animal,fraction=g.fraction,EA_N=e,k=g.kd_Nm_rad,gain=g.gain,strain=max(z['max_strain']for z in r),trunk_deg=max(z['trunk_deg']for z in r),alpha=min(z['limit']for z in r),alpha_entry=min(z['limit_entry']for z in r)))
 t=pd.DataFrame(out)
 b=t.groupby(['method','background'])[['strain','trunk_deg','alpha','alpha_entry']].agg(['min','max'])
 print(b.round(6).to_string())
 b.columns=['_'.join(x)for x in b.columns]
 save(t,'N_extant');save(b.reset_index(),'N_limits')
if __name__=='__main__':reference();extant()

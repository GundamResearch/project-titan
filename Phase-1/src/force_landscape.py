"""Exploratory transfer from displacement control to loads.

The high/low stiffness comparison for a prescribed torque direction p is
(p'C_low p)/(p'C_high p), C=(K+kI)^(-1). This is based on virtual work.
It is not the high/low energy ratio for an imposed angle vector p.
All load vectors are normalized. A finite gravity sag is not solved.
"""
from silhouette import *
from scipy.optimize import brentq
from scipy.linalg import eigvalsh
from functools import lru_cache
@lru_cache(1)
def data():
 return pd.read_csv(DATA/'outline_jobs.csv').query('level==1'), np.load(DATA/'outline_condensed.npz')
@lru_cache(256)
def inputs(name='outline',strips=1):
 df,z=data();v=pd.read_csv(DATA/'mount_route.csv').iloc[1:11][['x','z']].to_numpy()
 args=[]
 for key in ['low','high']:
  a=df.query('case==@name and route==@key').sort_values('guide')
  bs=[Bar(x.x,x.z,x.h,x.a,WW if 'width_'not in name else int(name[-2:])/1e3,x.slope)for x in a.itertuples()]
  assert checks(bs,v).valid.all()
  args.append(build_matrix(bs,v,[z[str(i)] for i in a.job],strips))
 return args
def outline(name='outline',strips=1,ea=540e3,rule='area'):
 a,b=inputs(name,strips);fac=1. if rule=='area' else a[1].sum()/b[1].sum()
 return compute(a,ea,strips),compute(b,ea*fac,strips)
def weights(b,sel):
 j=b['joints'][sel]
 M=loading(b,'short')['M'][sel,1]
 p=loading(b,'short',load='pull')['M'][sel,1]-M
 rev=loading(b,'short',load='reverse')['M'][sel,1]-M
 y=b['skull']-j
 assert np.allclose(p,y[:,0]*4000+y[:,2]*3000)
 n=len(j)
 return dict(gravity=M,cranial_vertical=y[:,0],pull=p,reverse=rev,
  first=modes(n)[:,0],last=modes(n)[:,-1],uniform=np.ones(n),middle=np.eye(n)[n//2])
def field(C0,C1,t):
 w=t/np.linalg.norm(t);u=C0@w;v=C1@w
 return dict(force_gain=(w@u)/(w@v),peak_rotation_ratio=abs(v).max()/abs(u).max(),
     low_peak=int(np.argmax(abs(u)))+1,high_peak=int(np.argmax(abs(v)))+1,low_compliance=w@u,high_compliance=w@v)
def spectrum(l,h,k):
 il=np.linalg.inv(l+k*np.eye(len(l)));ih=np.linalg.inv(h+k*np.eye(len(l)))
 r=eigvalsh(h+k*np.eye(len(l)),l+k*np.eye(len(l)))
 rc=eigvalsh(il,ih)
 assert np.isclose(r,rc,atol=1e-10,rtol=1e-9).all()
 return il,ih,r
def changes(fn):
 g=np.r_[0.,np.geomspace(1.,1e9,151)]
 t=[fn(b)for b in g]
 hits=np.nonzero(np.signbit(t[1:])!=np.signbit(t[:-1]))[0]
 return [brentq(fn,g[i],g[i+1]) for i in hits]
def main():
 b=dict(np.load(DATA/'mount_basis.npz'));sub=slice(1,10)
 j=b['joints'][sub];T=weights(b,sub)
 items=[]
 for name,_,_,_ in variants():
  items.append((name,*outline(name),T))
 for label,ea,rule in [('equal_volume',540e3,'volume'),('conservative',120e3,'area'),('stiff',1800e3,'area')]:
  items.append((label,*outline(ea=ea,rule=rule),T))
 items.append(('strip16',*outline(strips=16),T))
 c=read_basis();t2=weights(c,slice(0,13))
 items.extend([('regular_faces',*np.load(DATA/'face_reference.npz')['K'],t2),
 ('regular_cap',*[net(c,i,'prism')['K']for i in [False,True]],t2)])
 rows=[];rr=[];ttrs=[];vec=[];curves=[];boundary=[];plots=[]
 for name,L,H,t in items:
  for key,z in t.items():
   def rt(k):
    a,b,_=spectrum(L,H,k);return z@(a-b)@z
   roots=changes(rt)
   ttrs.append(dict(case=name,load=key,first_root_Nm_rad=roots[0]if roots else np.nan,n_crossings=len(roots),max_k=1.e9))
  ks=[0.,120e3,1.2e6,12e6]
  for k in ks:
   a,bb,r=spectrum(L,H,k)
   for i,d in enumerate(r):
    rr.append(dict(case=name,n=len(L),k_Nm_rad=k,index=i+1,eigenvalue=d,n_higher=int((r>1).sum())))
   for key,z in t.items():
    rec=field(a,bb,z)
    alpha=z@H@z/(z@L@z)
    rows.append(dict(case=name,k_Nm_rad=k,load=key,imposed_gain=(z@H@z+k*(z@z))/(z@L@z+k*(z@z)),route_imposed=alpha,**rec))
    if name=='outline':
     p=z/np.linalg.norm(z)
     for i in range(9):vec.append(dict(load=key,k_Nm_rad=k,gap=i+1,unit_torque=p[i],high_rad_per_Nm=(bb@p)[i],low_rad_per_Nm=(a@p)[i]))
  if name not in ['outline','regular_faces','regular_cap','equal_volume','strip16','stiff','conservative','short_070']:continue
  for k in np.r_[0.,np.geomspace(1000.,1.e8,161)]:
   a,bb,r=spectrum(L,H,k)
   for key,z in t.items():
    curves.append(dict(case=name,load=key,k_Nm_rad=k,**field(a,bb,z)))
   if name=='outline':
    # For a vertical point force cranial to the entire subchain,
    # p(x) = x*1 - joint_x. Real roots delimit changes of benefit sign.
    D=a-bb;P=np.column_stack((np.ones(9),-j[:,0]));G=P.T@D@P
    roots=np.roots([G[0,0],G[0,1]+G[1,0],G[1,1]])
    x=np.sort(roots.real[np.isreal(roots)&(roots.real>j[-1,0])])
    boundary.append(dict(k_Nm_rad=k,n_cranial=len(x),first_x_m=x[0] if len(x)else np.nan,second_x_m=x[1]if len(x)>1 else np.nan))
    for pos in np.arange(2.1,6.101,.025):
     u=pos-j[:,0];g=u@a@u/(u@bb@u)
     plots.append(dict(k_Nm_rad=k,x_m=pos,stiffness_ratio=g))
 for n,y in [('controlled',rows),('gain_spectrum',rr),('controlled_crossings',ttrs),('controlled_vectors',vec),('controlled_curves',curves),('vertical_boundary',boundary),('vertical_field',plots)]:
  csvout(pd.DataFrame(y),RES/(n+'.csv'))
 df=pd.DataFrame(rows);print(df.query("case=='outline' and k_Nm_rad==0")[['load','force_gain','imposed_gain','peak_rotation_ratio','low_peak','high_peak']].round(4).to_string(index=False))
 print(df.query("case=='outline'").pivot(index='load',columns='k_Nm_rad',values='force_gain').round(4).to_string())
 print(pd.DataFrame(boundary).iloc[::32].to_string(index=False))
 print(pd.DataFrame(ttrs).query("case=='outline'").to_string(index=False))
 print(pd.DataFrame(rr).query('index==1 and k_Nm_rad==0')[['case','n_higher']].to_string(index=False))
if __name__=='__main__':main()
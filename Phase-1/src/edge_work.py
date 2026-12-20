"""Where does the elastic work go under a fixed small torque field?
Exploratory, exact series-compliance decomposition at zero substrate stiffness.
The apparent number of parallel endpoint supports is a compliance multiplier,
not a count of anatomical insertions. No finite sag or strength inferred.
"""
from force_landscape import *
def calculate(key,group,units,limit=False):
 ps=[Bar(r.x,r.z,r.h,r.a,.04,r.slope)for r in group.itertuples()]
 a=pd.read_csv(DATA/'mount_route.csv').iloc[1:11][['x','z']].to_numpy()
 y=checks(ps,a)
 d=data()[1]
 compliance=[]
 for i in group.job:
  W=np.tile(np.eye(4),(1,16))/16.
  compliance.append(W @ d[str(i)] @ W.T)
 ref=inputs()[['low','high'].index(key)]
 R=ref[0];L=ref[1]
 unit=y[['dx_m','dz_m']].to_numpy()/y.length_m.to_numpy()[:,None]
 assert np.allclose(np.diag(R),y.arm_m)
 samples=[];xtra=[];T={}
 for name,p0 in units.items():
  p=p0/np.linalg.norm(p0)
  t=p/y.arm_m.to_numpy();W=L*t*t
  loads=t[:,None]*unit
  f=np.zeros((10,4));f[1:,:2]=loads;f[:-1,2:]=-loads
  z=np.array([v@c@v for v,c in zip(f,compliance)])
  for i,r in enumerate(z):
   samples.append(dict(route=key,load=name,post=i+1,soft_component_times_EA=W[i]if i<9 else np.nan,
      solid_component=r,equivalent_unit_tension=t[i] if i<9 else np.nan,fx_N_per_Nm=-np.sum(f[i,::2]),fz_N_per_Nm=-np.sum(f[i,1::2])))
  T[name]=np.r_[W.sum(),z[0],z[1:-1].sum(),z[-1]]
  for ea in [120e3,540e3,1800e3]:
   for n in [1,2,5,10,100]:
    # Matrix solution after scaling each of the terminal compliance blocks
    # (neither terminal contributes any off-diagonal entries).
    F=ref[2].copy();F[0,0]-=(1-1/n)*z[0]/(t[0]**2)if t[0] else 0.
    F[-1,-1]-=(1-1/n)*z[-1]/(t[-1]**2)if t[-1] else 0.
    K=R.T@np.linalg.solve(np.diag(L/ea)+F,R)
    C=p@np.linalg.solve(K,p)
    direct=T[name]@np.array([1/ea,1/n,1,1/n])
    assert np.isclose(C,direct,rtol=1.e-8,atol=1.e-17)
    xtra.append(dict(route=key,load=name,EA_N=ea,terminal_stiffness=n,solver=C,decomposition=direct,relative_error=abs(C/direct-1)))
 return T,samples,xtra
def main():
 mount=dict(np.load(DATA/'mount_basis.npz'));t=weights(mount,slice(1,10));df,d=data()
 us=[];samples=[];audit=[]
 for k in ['low','high']:
  a,s,e=calculate(k,df.query('case=="outline" and route==@k').sort_values('guide'),t)
  us.append(a);samples.extend(s);audit.extend(e)
 csvout(pd.DataFrame(samples),RES/'outline_components.csv');csvout(pd.DataFrame(audit),RES/'outline_energy_check.csv')
 summary=[];split=[];curve=[]
 for load in t:
  l,h=[a[load]for a in us]
  diff=l-h
  for k,u in zip(['low','high'],[l,h]):
   C=u*np.array([1/540e3,1,1,1]);total=C.sum()
   split.append(dict(load=load,route=k,compliance=total,soft_fraction=C[0]/total,
    caudal_fraction=C[1]/total,inner_fraction=C[2]/total,cranial_fraction=C[3]/total,
    end_fraction=(C[1]+C[3])/total))
  for scheme in ['both','caudal','cranial']:
   m=np.ones(4);m[0]=1/540e3;mask=np.array([False,scheme!='cranial',False,scheme!='caudal'])
   fixed=diff[~mask]@m[~mask];variable=diff[mask].sum()
   root=-variable/fixed if fixed else np.nan
   v=m.copy();v[mask]=0.
   summary.append(dict(load=load,stiffened=scheme,gain=l@m/(h@m),gain_if_rigid=l@v/(h@v),multiplier_crossing=root if root>0 else np.nan,
      delta_soft_1_Nm=diff[0]/540e3,delta_caudal=diff[1],delta_inner=diff[2],delta_cranial=diff[3]))
   for n in np.geomspace(1.,100.,81):
    x=m.copy();x[mask]=1./n
    ea=-diff[0]/(diff[1:]@x[1:])if diff[1:]@x[1:] else np.nan
    curve.append(dict(load=load,stiffened=scheme,multiplier=n,gain=l@x/(h@x),EA_at_equality_N=ea if ea>0 else np.nan))
 csvout(pd.DataFrame(summary),RES/'edge_breakpoints.csv');csvout(pd.DataFrame(split),RES/'edge_shares.csv');csvout(pd.DataFrame(curve),RES/'edge_curves.csv')
 print(pd.DataFrame(summary).query("load=='gravity' or load=='pull'").round(8).to_string(index=False))
 print(pd.DataFrame(split).query("load=='gravity'").round(7).to_string(index=False))
 print(pd.DataFrame(curve).query("stiffened=='both' and multiplier==1.").round(4).to_string(index=False))
if __name__=='__main__':main()
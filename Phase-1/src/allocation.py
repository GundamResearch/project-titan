"""Minimax capacity with multi-joint paths and optional pelvic recruitment.
Variable x is volume (litres) of each cable's muscle assigned to an eligible
compartment. Locations can exchange force by a cost-free tendon: optimistic.
Tensions and bending forces follow directly from the volume. No fibre packing,
wrap, strength or muscle location should be inferred from a feasible result.
"""
from packing import *
from scipy.optimize import linprog
def resources(g):
 arms=pd.read_csv(RES/'space_budget.csv')
 b=arms.query("angle==3. and fibre_ratio==.55 and load=='stand'")
 parts={}
 for k in ['sail','hump']:
  parts[k]=[p for p in build(k)[0]if p.group in ['Torso','Sail']]
 d={}
 for key,(a,t)in PROFILES.items():
  V=[(p.T,(1.-t)*(a if p.group=='Sail'else 1.))for p in parts['sail']]+[(p.T,t)for p in parts['hump']]
  extra=1000*Space(V,-.12,.48,g['nodes'][0,2]).section(0.)[0]
  d[key]=np.r_[extra,b[b.profile==key].dorsal_litres.values]
 return d
def solve_all(g,V,key,load,span=1,extension=0,stress_limit=None,pre=.03,angle=3.,max_high=None,anchors=10,fibre=.55):
 o=loading(g,key,load=load,prestrain=pre)
 n=len(g['joints']);dx=np.diff(g['nodes'][:,0]);base=.34*g['h0']
 U=[];B=[];D=[];M=[];tags=[]
 height=ROUTES[key][0] if max_high is None else max_high
 for capture in ([0.,height] if height>0 else [0.]):
  line=path(g,.70,capture);tips=line['tips']
  for i in range(n):
   for j in range(i+1,min(n,i+span)+1):
    u=tips[j]-tips[i];u=u/np.linalg.norm(u)
    a=np.zeros(n);a[i:j]=np.cross(tips[j]-g['joints'][i:j],u)[:,1]
    if a[i:j].min()<1e-9:continue
    # conservative aligned first-order excursion. 1 litre supplies 0.3 / lf kN
    lf=max(fibre*dx[i:j].sum(),a.sum()*np.deg2rad(angle)/.25)
    force=.300/lf
    f=np.zeros((n+1,3));f[i]=u*force;f[j]=-u*force
    b=f[:,0]*(line['h']-base)
    bins=list(range(i+1,j+1))
    if i==0 and extension:bins.append(0)
    for bin_id in bins:
     U.append(a*force);M.append(b);D.append(f[:,2]);B.append(bin_id)
     tags.append((i,j,capture,bin_id,float(force)))
 U=np.array(U).T;M=np.array(M).T;D=np.array(D).T
 B=np.eye(n+1)[B].T
 # equilibrium kN m, demands net of passive support
 m=(o['M'][:,1]-o['pas']['T']*o['pas']['r'])/1000
 fp,bp=tension_reactions(o['pas'],o['pas']['T'],g['nodes'],base)
 fp=fp[:,2]*.001;bp=bp[:,1]*.001
 Z=.04*.7*AP**2/6;A=.04*.7*AP
 mult=np.ones(n+1);mult[0]=anchors
 C=[np.column_stack([B,-V])];r=[np.zeros(n+1)]
 if stress_limit:
  for i,j in product([-1.,1.],repeat=2):
   C.append(np.column_stack([.001*(i*M/Z+j*D/A)[:-1],np.zeros(n)]))
   r.append((mult*stress_limit-.001*(i*bp/Z+j*fp/A))[:-1])
 Ueq=np.column_stack([U,np.zeros(n)])
 sol=linprog(np.r_[np.zeros(len(tags)),1.],A_ub=np.vstack(C),b_ub=np.concatenate(r),A_eq=Ueq,b_eq=m,bounds=(0,None),method='highs')
 if not sol.success:
  assert sol.status==2,sol.message
  return dict(stress_feasible=False),[]
 # Break degeneracy by minimizing total muscle without materially changing the optimum.
 f=sol.fun;sol2=linprog(np.r_[np.ones(len(tags)),0.],A_ub=np.vstack(C),b_ub=np.concatenate(r),A_eq=Ueq,b_eq=m,bounds=[(0,None)]*len(tags)+[(0,f+1.e-6)],method='highs')
 assert sol2.success
 x=sol2.x[:-1];moment=U@x;Y=B@x;stress=.001*(abs(M@x+bp)/Z+abs(D@x+fp)/A)/mult
 err=max(abs(moment-m));assert max(Y/V)<=f+2e-6 and err<1e-6
 if stress_limit:assert stress[:-1].max()<=stress_limit+1e-4
 keep=[]
 for ii in np.flatnonzero(x>1.e-6):
  i,j,h,c,z=tags[ii]
  keep.append(dict(origin=i,insertion=j,capture=h,compartment=c-1,litres=x[ii],equivalent_tension_kN=z*x[ii]))
 return dict(stress_feasible=True,minimax=f,possible_at_100pct=bool(f<=1.),possible_at_50pct=bool(f<=.5),pelvic_available_L=V[0] if extension else 0.,pelvic_used_L=Y[0],total_kg=x.sum()*1.06,peak_screen_MPa=max(stress[:-1]),min_length_residual_Nm=1000*err),keep
def main():
 g=read_basis();V=resources(g);r=[];detail=[]
 for key,ld,span,pel,limit in product(PROFILES,['stand','pull'],[1,3,5],[0,1],[None,100.,150.]):
  m=dict(profile=key,load=ld,span=span,pelvic=pel,allowable_MPa=limit)
  out,sel=solve_all(g,V[key],key,ld,span,pel,limit)
  r.append(m|out)
  if limit==100 and span==5 and pel==1:detail.extend([m|q for q in sel])
 df=pd.DataFrame(r);csvout(df,RES/'allocation.csv');csvout(pd.DataFrame(detail),RES/'allocation_choices.csv')
 print(df.query("load=='stand' and (span==1 and pelvic==0 or span==5 and pelvic==1) and (allowable_MPa!=allowable_MPa or allowable_MPa==100.)")[['profile','span','pelvic','allowable_MPa','stress_feasible','minimax','total_kg','peak_screen_MPa']].round(3).to_string(index=False))
if __name__=='__main__':main()
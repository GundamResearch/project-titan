"""Exploratory stress tests of the passive pattern result.

Matching the amount of tensile material does not control post volume. Here both
can be fixed. Evaluate independent changes in transverse width and aspect ratio,
in the shared fraction of attachment compliance, and in links crossing more
than one joint. Use the same geometric volume in all soft-link comparisons.
"""
from network import *
from solid import h27
from itertools import product
from scipy.optimize import brentq
from concurrent.futures import ProcessPoolExecutor
import os
def post_cases():
 b=read_basis()
 a,c=(net(b,h,'prism') for h in (False,True))
 low=a['d'].sum();high=c['d'].sum()
 # Exclude the high-budget, similar-shape pair. Its low AP would be
 # 151.96 mm, overlapping the 150 mm contact spacing before deformation.
 for label,budget in [('same_section',None),('low',low),('geometric_mean',np.sqrt(low*high)),('high',high)]:
  for which,role in enumerate(['low','high']):
   g=[a,c][which];r=1. if budget is None else budget/g['d'].sum()
   for kind in (['AP_fixed','similar'] if label in ('low','geometric_mean') else ['AP_fixed']):
    w0=WW*(r if kind=='AP_fixed'else np.sqrt(r));ap0=AP*(1. if kind=='AP_fixed'else np.sqrt(r))
    assert ap0<np.diff(b['nodes'][:14,0]).min()
    yield label,kind,role,w0,ap0,g
def solve_solid(inp):
 h,w,ap,level=inp
 nx,ny,dx=[(3,2,.027),(4,2,.020),(5,3,.015)][level]
 if w>.06:ny=max(ny,min(5,int(np.ceil(w/dx))))
 z=h27(h,nx,ny,max(3,int(np.ceil(h/dx))),width=w,ap=ap)
 return dict(width=w,ap=ap,refinement=level,**z)
def make_inputs():
 jobs=sorted(set((h,w,ap,l)for label,k,role,w,ap,g in post_cases()for j,h in enumerate(g['d'])for l in ([0,1,2] if j in [0,6,13] else [1])))
 with ProcessPoolExecutor(max_workers=min(10,int(os.getenv('TITAN_WORKERS','10'))))as pool:
  v=list(pool.map(solve_solid,jobs))
 df=pd.DataFrame(v)
 csvout(df,RES/'budget_solids.csv')
 print('H27 cases',len(df))
 return {(r['height_m'],r['width'],r['ap']):np.array([r['cx'],r['cy'],r['cz']])for r in v if r['refinement']==1}
def graphs(b,g,C,share=1.,spans=(1,),V=None):
 n=len(g['L'])
 # V is rigidity times length, i.e. E times total tensile material volume.
 U=g['tips'];st=np.array([(i,i+k)for k in spans for i in range(n+1-k)])
 i,j=st.T;dr=U[j]-U[i];le=np.linalg.norm(dr,axis=1);dir=dr/le[:,None]
 # Unit moment from a straight path. At every crossed joint the distal point
 # has a virtual rotation relative to the proximal point at that joint.
 y=U[j][:,None,:]-b['joints'][:n]
 R=np.cross(y,dir[:,None,:])[:,:,1]
 R*=(i[:,None]<=np.arange(n))&(j[:,None]>np.arange(n))
 B=np.eye(n+1)[j]-np.eye(n+1)[i]
 D=(B[:,:,None]*dir[:,None,:]).reshape(len(st),-1)
 EA=540000 if V is None else V/le.sum()
 flex=(D*C.ravel())@D.T
 S=np.diag(le/EA+(1-share)*flex.diagonal())+share*flex
 K=R.T@np.linalg.solve(S,R)
 assert np.allclose(K,K.T,atol=1e-7)
 return K
def loads(b,low,high):
 n=len(low);v=modes(n)
 x=loading(b,'short')['M'][:n,1]
 y=loading(b,'short',load='pull')['M'][:n,1]-x
 z=np.eye(n)
 for label,a in [('gravity',x),('oral_force',y),('mid_joint',z[6]),('dipole',z[6]-z[7]),('smooth',v[:,0]),('alternating',v[:,-1])]:
  t=a/np.linalg.norm(a)
  for k in [0,1.2e5,1.2e6,12e6]:
   lo,hi=[np.linalg.solve(m+k*z,t)for m in (low,high)]
   yield dict(load=label,ground_Nm_rad=k,compliance_ratio=(t@hi)/(t@lo),
    max_rotation_ratio=abs(hi).max()/abs(lo).max(),low_compliance=float(t@lo),high_compliance=float(t@hi))
def main():
 b=read_basis();solids=make_inputs()
 a,c=[net(b,h,'prism')for h in (False,True)];V=540000.*a['L'].sum()
 systems={};metrics=[]
 for label,kind,role,w,ap,g in post_cases():
  C=np.vstack([solids[(h,w,ap)] for h in g['d']])
  K=graphs(b,g,C,V=V)
  systems.setdefault((label,kind),{})[role]=(g,C)
  if label=='same_section':
   ref=net(b,role=='high','prism',EA=V/g['L'].sum())['K']
   assert np.linalg.norm(ref-K)/np.linalg.norm(ref)<1e-5
  metrics.append(dict(budget=label,change=kind,route=role,width_mm=w*1000,ap_mm=ap*1000,
    post_gross_L=1000*g['d'].sum()*w*ap,link_gross_L=V/120.e6*1.e3,EA_kN=V/1000/g['L'].sum(),riskiest_length_over_AP=max(g['d'])/ap))
 csvout(pd.DataFrame(metrics),RES/'budget_sections.csv')
 curves=[];summary=[];spans=[];force=[]
 for key,pair in systems.items():
  basis=dict(budget=key[0],change=key[1])
  def pair_K(s,sp=(1,)):
   return [graphs(b,*pair[r],share=s,spans=sp,V=V)for r in ('low','high')]
  def gain(s,sp=(1,)):
   l,h=pair_K(s,sp)
   return energies(h)/energies(l)
  ss=np.linspace(0,1,201);ratios=np.vstack([gain(s) for s in ss])
  for i,j in product(range(len(ss)),range(13)):
   curves.append(dict(**basis,shared_fraction=ss[i],pattern=j+1,gain=ratios[i,j]))
  for j in range(13):
   rule=lambda s:gain(s)[j]-1.
   z=np.nonzero((ratios[:-1,j]-1.)*(ratios[1:,j]-1.)<=0.)[0]
   roots=[brentq(rule,ss[i],ss[i+1])for i in z]
   summary.append(dict(**basis,pattern=j+1,independent=ratios[0,j],shared=ratios[-1,j],
    n_crossings=len(roots),first_root=min(roots,default=np.nan),end_root=max(roots,default=np.nan)))
  l,h=pair_K(1.)
  force.extend([basis|v for v in loads(b,l,h)])
  for edges in [(1,),(1,2),(1,2,3),(1,3,5),(1,2,3,4,5),(2,),(3,),(5,)]:
   l,h=pair_K(1.,edges)
   for j,r in enumerate(energies(h)/energies(l)):
    spans.append(dict(**basis,spans='-'.join(map(str,edges)),rank_low=np.linalg.matrix_rank(l),rank_high=np.linalg.matrix_rank(h),
      pattern=j+1,gain=r,k_low=energies(l)[j],k_high=energies(h)[j]))
 for rows,key in [(curves,'sharing'),(summary,'sharing_threshold'),(spans,'long_links'),(force,'force_control')]:csvout(pd.DataFrame(rows),RES/(key+'.csv'))
 print(pd.DataFrame(summary).query('pattern==1 or pattern==13').round(4).to_string(index=False))
 print(pd.DataFrame(force).query("budget=='same_section' and ground_Nm_rad==1200000")[['load','compliance_ratio']].round(5).to_string(index=False))
if __name__=='__main__':main()
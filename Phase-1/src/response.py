"""Linearized 63-DOF response about a balanced neutral pose. Rotations x roll, y pitch, z yaw.
Generalized mass from exact cut subbodies, with equilibrium balancing moments held constant.
"""
import numpy as np,pandas as pd
from scipy.linalg import eigh,expm,solve
from scipy.integrate import solve_ivp,trapezoid
from scipy.spatial.transform import Rotation
from network import *
from mechanics import *
def skew(v):
 x,y,z=v;return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def inertial_blocks(g,d):
 n=len(d);P=g['joints'];M=np.zeros((3*n,3*n));H=M.copy();eye=np.eye(3)
 for j in range(n):
  Q=d[j];uj=Q[1:,0]-Q[0,0]*P[j];z=np.array([0,0,1.])
  for i in range(j+1):
   aa=slice(3*i,3*i+3);bb=slice(3*j,3*j+3)
   A=Q[1:,1:]-np.outer(P[i],Q[0,1:])-np.outer(Q[1:,0],P[j])+Q[0,0]*np.outer(P[i],P[j])
   m=np.trace(A)*eye-A.T
   h=G*(np.outer(uj,z)-uj[2]*eye)
   if i==j:h=.5*(h+h.T)
   M[aa,bb]=m;M[bb,aa]=m.T;H[aa,bb]=h;H[bb,aa]=h.T
 return M,H
def mass_check(g,d):
 # Independent recursion on the exact first and second moments between consecutive cuts
 M,H=inertial_blocks(g,d);p=g['joints']
 part=np.concatenate([d[:-1]-d[1:],d[-1:]])
 w=np.random.default_rng(2328).normal(0,.25,p.shape);v=w.ravel()
 kinetic=0.;J=np.zeros((3,4))
 for j,q in enumerate(part):
  J[:,1:]+=skew(w[j]);J[:,0]-=skew(w[j])@p[j]
  kinetic+=np.trace(J@q@J.T)
 def potential(e):
  A=np.eye(3);b=np.zeros(3);energy=0.
  for j,q in enumerate(part):
   R=Rotation.from_rotvec(w[j]*e).as_matrix()
   b+=A@(p[j]-R@p[j]);A=A@R
   energy+=G*(A@q[1:,0]+b*q[0,0])[2]
  return energy
 h=.0007
 fd=(potential(h)-2*potential(0)+potential(-h))/h**2
 return abs(kinetic/(v@M@v)-1),abs(fd/(v@H@v)-1)
def tip_map(g):
 return np.hstack([-skew(g['skull']-p)for p in g['joints']])
def surface(g,key='ligament',topology='midline',ell=.02,rigidity=1.,pre_ratio=0.,control=None):
 """Tangents for a centred line, or paired crossed lines at ±ell.
 Shared AP, vertical and lateral tip displacements. A frame extension includes transverse twist.
 Rigid prestress curvature optionally included as a bracket, not a full prestressed beam solution.
 """
 n=len(g['joints']);K0=np.zeros((n*3,n*3))
 if control is None:
  p=passives(g,key,DEFAULT);ea=p['EA']*rigidity
  if np.max(ea)==0:return K0,K0
 else:
  p=path(g,.85,.9 if control=='high'else 0.)
  ea=np.ones(n)*540000.*rigidity
 axes=g['nodes'];h=p['h'];d=h-.34*g['h0'];c=compliance(d,'prism')
 dof=4; C=np.zeros((len(h),dof))
 C[:,:3]=c
 a=AP;b=WW;J=a*b**3*(1/3-.21*b/a*(1-(b/a)**4/12.))
 C[:,3]=d/((EB*RED/(2*1.30))*J)
 if topology=='midline':pairs=[(0.,0.)]
 elif topology=='parallel':pairs=[(-ell,-ell),(ell,ell)]
 else:pairs=[(-ell,ell),(ell,-ell)]
 R=[];D=[];cl=[];geo=K0.copy()
 for y0,y1 in pairs:
  for i in range(n):
   p1=p['tips'][i]+[0,y0,0];p2=p['tips'][i+1]+[0,y1,0]
   r=p2-g['joints'][i];t=p2-p1;L=np.linalg.norm(t);u=t/L
   sl=slice(i*3,(i+1)*3);idx=slice(i*dof,(i+1)*dof);idx2=slice((i+1)*dof,(i+2)*dof)
   v=np.zeros(3*n);v[sl]=np.cross(r,u);R.append(v)
   f=np.zeros(dof*(n+1));f[idx]=-np.r_[u,-y0*u[0]];f[idx2]=np.r_[u,-y1*u[0]]
   D.append(f);cl.append(len(pairs)*L/ea[i])
   A=-skew(r)
   geom=A.T@(np.eye(3)-np.outer(u,u))@A/L+(np.outer(u,r)+np.outer(r,u))/2-(u@r)*np.eye(3)
   geo[sl,sl]+=pre_ratio*ea[i]/len(pairs)*geom
 D=np.array(D);R=np.array(R)
 S=np.diag(cl)+(D*C.ravel())@D.T
 return R.T@np.linalg.solve(S,R),geo
def matrices(g,key,match='native',scale=1.,topology='midline',ell=.020,rigid=1.,pre=0.,control=None):
 q,d=mix(g,*PROFILES[key],match);M,H=inertial_blocks(g,d)
 h=(g['h0'][:-1]+g['h0'][1:])*.5
 kp=scale*1.20e6*np.clip((h/.30)**2,.15,2.)
 kb=np.diag(np.outer(kp,[.45,1.,.55]).ravel())
 mat,geo=surface(g,key,topology,ell,rigid,pre,control=control)
 K=kb+H+mat+geo
 return M,K,mat,kb,H
def compliance_summary(K,mat,omega,V,g):
 n=len(g['joints'])
 A=np.tile(np.eye(3),(1,n));B=tip_map(g)
 r=A@np.linalg.solve(K,A.T);delta=B@np.linalg.solve(K,B.T)
 nm=B@V;f=np.argmax(nm[2]**2/omega**2);lat=np.argmax(nm[1]**2/omega**2)
 return dict(first_hz=omega[0]/(2*np.pi),vertical_dominant_hz=omega[f]/(2*np.pi),lateral_dominant_hz=omega[lat]/(2*np.pi),
  tip_vertical_mm_per_kN=delta[2,2]*1e6,tip_lat_mm_per_kN=delta[1,1]*1e6,
  end_torsion_Nm_rad=1./r[0,0],end_pitch_Nm_rad=1./r[1,1],end_yaw_Nm_rad=1./r[2,2],material_roll_trace=np.trace(mat[::3,::3]))
def impulse(g,M,K,omega,V,force=np.array([0.,400.,-1000.]),width=.10,zeta=.08,verify=False):
 # Exact response to f(t)=sin(pi t / width) truncated at width
 B=tip_map(g);proj=V.T@B.T@force
 w=omega;a=zeta*w;wd=w*np.sqrt(1.-zeta*zeta);u=np.pi/width
 U=proj/(w*w-u*u+2j*a*u)
 C=-U;D=(-1j*u*U+a*C)/wd
 t=np.linspace(0,2,2001);idx=t<=width+1e-12
 t1=t[idx,None]
 def im(v):return v.imag
 def h(t):return np.exp(-a*t)*(C*np.cos(wd*t)+D*np.sin(wd*t))
 def hd(t):return -a*h(t)+np.exp(-a*t)*wd*(-C*np.sin(wd*t)+D*np.cos(wd*t))
 q=np.zeros((len(t),len(w)));qd=q.copy()
 q[idx]=im(U*np.exp(1j*u*t1)+h(t1));qd[idx]=im(1j*u*U*np.exp(1j*u*t1)+hd(t1))
 t2=(t[~idx,None]-width);q0=q[idx][-1];vel0=qd[idx][-1];D0=(vel0+a*q0)/wd
 q[~idx]=np.exp(-a*t2)*(q0*np.cos(wd*t2)+D0*np.sin(wd*t2))
 qd[~idx]=-a*q[~idx]+np.exp(-a*t2)*wd*(-q0*np.sin(wd*t2)+D0*np.cos(wd*t2))
 head=q@(B@V).T;theta=q@V.T
 energy=.5*np.sum(qd*qd+(w*q)**2,axis=1)
 load=np.where(idx,np.sin(t*u),0.)
 work=trapezoid(load*(qd@proj),t)
 diss=trapezoid(2*((qd**2)@a),t)
 errbal=abs(work-diss-energy[-1])/max(abs(work),1e-12)
 verified=None
 if verify:
  def f(s,v):return np.r_[v[len(w):],(np.sin(s*u)if s<=width else 0.)*proj-w*w*v[:len(w)]-2*a*v[len(w):]]
  sol=solve_ivp(f,[0,.45],np.zeros(2*len(w)),method='DOP853',t_eval=t[:451],rtol=2.e-9,atol=1.e-10)
  verified=np.max(abs(sol.y[:len(w)].T@(B@V).T-head[:451]))
  assert verified<5e-6
 fields=dict(t_s=t,x_mm=head[:,0]*1e3,y_mm=head[:,1]*1e3,z_mm=head[:,2]*1e3,energy_J=energy)
 summary=dict(peak_vertical_mm=abs(head[:,2]).max()*1e3,peak_lateral_mm=abs(head[:,1]).max()*1e3,peak_joint_deg=np.degrees(np.max(abs(theta))),work_J=work,energy_residual=errbal,dop853_max_error_m=verified)
 return fields,summary
def main():
 g=read_basis()
 err=mass_check(g,mix(g,1.,.55)[1]);assert max(err)<5e-5
 print('mass and gravity check',err)
 responses=[];ts=[];modesdata=[]
 for match,key,scale in product(['native','fixed'],PROFILES,[.3,1.,3.]):
  M,K,mat,kb,H=matrices(g,key,match,scale)
  ev,V=eigh(K,M);stable=ev.min()>0
  meta=dict(profile=key,match=match,baseline_scale=scale,stable=stable,min_eig=ev.min())
  if not stable:responses.append(meta);continue
  w=np.sqrt(ev);s=compliance_summary(K,mat,w,V,g)
  detail=scale==1 and match=='native'
  out,ss=impulse(g,M,K,w,V,verify=detail and key in ['short','ligament'])
  responses.append(dict(**meta,**s,**ss))
  if scale==1:
   ts.append(pd.DataFrame(dict(profile=key,match=match,**out)))
   for i,om in enumerate(w):modesdata.append(dict(key=key,match=match,mode=i+1,hz=om/(2*np.pi),vertical_receptance=(tip_map(g)@V[:,i])[2]**2/om**2))
 df=pd.DataFrame(responses)
 csvout(df,RES/'dynamic_response.csv');csvout(pd.concat(ts,ignore_index=True),RES/'head_trace.csv');csvout(pd.DataFrame(modesdata),RES/'natural_frequencies.csv')
 print(df.query("match=='native' and baseline_scale==1")[['profile','first_hz','tip_vertical_mm_per_kN','end_torsion_Nm_rad','peak_vertical_mm','peak_joint_deg','energy_residual']].round(5).to_string(index=False))
 rows=[]
 for top,level,ell,pr in product(['midline','parallel','crossed'],['low','high'],[.018,.06,.12],[0.,.01,.03]):
  if top=='midline' and ell!=.018:continue
  M,K,mat,kb,H=matrices(g,'sail',topology=top,ell=ell,pre=pr,control=level)
  v,V=eigh(K,M);assert v.min()>0
  rows.append(dict(topology=top,height=level,halfwidth_m=ell,assumed_prestretch=pr,**compliance_summary(K,mat,np.sqrt(v),V,g)))
 d=pd.DataFrame(rows);csvout(d,RES/'torsion.csv')
 print(d.query('assumed_prestretch==0 and halfwidth_m==.018')[['topology','height','end_torsion_Nm_rad','end_pitch_Nm_rad','material_roll_trace']].round(3).to_string(index=False))
 save_json(RES/'response_validation.json',dict(mass_check=err[0],gravity_check=err[1],max_energy_residual=df.energy_residual.max(),max_adaptive_diff_m=df.dop853_max_error_m.max(),unstable=int((~df.stable).sum())))
if __name__=='__main__':main()